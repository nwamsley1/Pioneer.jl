# ©2026 Washington University
#
# This file is part of Pioneer.jl and is licensed under the
# Washington University non-commercial research license.
# See the LICENSE file in the project root for full terms.

"""
Make a real HTTP request to the Koina API with retries. Production path.
Tests typically don't call this directly — they call `make_koina_request`
which dispatches through the active `AbstractKoinaClient` (see
koina_client.jl) and may resolve to a `SyntheticKoinaClient`.

The `poster` kwarg is a dependency-injection seam for unit tests: the
default is `HTTP.post` with read and connect timeouts (`_koina_post`), but tests can pass a callable returning a
mock response object (anything with a `.body::Vector{UInt8}` field
holding JSON-encoded bytes) to exercise the retry / error-handling
logic without network access.
"""
# A request that has not answered in this long is abandoned and retried. HTTP.jl waits forever by
# default, so a single stalled response used to hang a whole library build (one of the 24
# concurrent workers never returned) without ever reaching the retry loop below.
const KOINA_READ_TIMEOUT_S = 300
const KOINA_CONNECT_TIMEOUT_S = 30

_koina_post(url; body, readtimeout::Real = KOINA_READ_TIMEOUT_S) =
    HTTP.post(url; body = body, readtimeout = readtimeout, connect_timeout = KOINA_CONNECT_TIMEOUT_S)

function make_koina_http_request(json_data::String,
                          model_url::String;
                          max_attempts::Int = 100,
                          retry_delay::Float64 = 1.0,
                          poster = _koina_post)
    attempt = 1


    while attempt <= max_attempts
        try
            response = JSON.parse(String(poster(model_url, body=json_data).body), dicttype=Dict{String,Any})
            if !haskey(response, "error")
                return response
            end
            throw(KoinaRequestError("Error in response", attempt, response))
        catch e
            if attempt == max_attempts
                @user_error "Failed after $max_attempts attempts: $e"
                rethrow(e)
            end
            if e isa KoinaRequestError
                @debug_l2 "Request failed (attempt $attempt): $(e.message)"
            else
                @debug_l2 "Request failed (attempt $attempt): $(sprint(showerror, e))"
            end
        end
        sleep(retry_delay)
        attempt += 1
    end
    error("Koina API request failed after $max_attempts attempts. This may indicate network issues, API rate limiting, or service unavailability. Check your internet connection and try again later.")
end

"""
    make_koina_request(json_data, model_url) -> Dict{String,Any}

Public entry point. Routes through the currently active `AbstractKoinaClient`
(`HttpKoinaClient` by default, `SyntheticKoinaClient` when installed via
`with_koina_client(...)` for offline tests).
"""
make_koina_request(json_data::String, model_url::String; kwargs...) =
    koina_request(current_koina_client(), json_data, model_url)



"""
    make_koina_batch_requests(json_vec, model_url;
                              concurrency = 24, transform = identity)

Send every JSON string in `json_vec` to `model_url` while keeping at most
`concurrency` HTTP requests active at the same time.
Returns `transform(response)` for each request, in the **original order**.

The workers are `Threads.@spawn`ed, so decoding a response (`JSON.parse` inside
the client, then `transform`) runs on all threads instead of the one thread an
`@async` pool shares. A 1,000-precursor Altimeter response is ~10 MB of JSON and
takes ~0.6 s to decode, so with `@async` workers the decode (not Koina) limited a
library build to ~1.7 requests per second.
"""
function make_koina_batch_requests(json_vec::Vector{String},
                                   model_url::String;
                                   concurrency::Int = 24,
                                   transform = identity)

    n          = length(json_vec)
    results    = Vector{Any}(undef, n)          # output buffer (one slot per worker write)
    job_chan   = Channel{Tuple{Int,String}}(n)  # work queue, holds every job

    # Capture the active Koina client from the calling task. Each spawned
    # worker starts with a fresh task_local_storage, so without this the
    # workers fall back to the default HttpKoinaClient — bypassing any
    # RecordingKoinaClient / FixtureKoinaClient / SyntheticKoinaClient
    # installed by the caller via `with_koina_client`.
    parent_client = current_koina_client()

    for (idx, js) in pairs(json_vec)
        put!(job_chan, (idx, js))               # never blocks: capacity n
    end
    close(job_chan)                             # signal "no more jobs"

    # ───────────────── worker task definition ─────────────────────────
    function worker()
        with_koina_client(parent_client) do
            for (idx, js) in job_chan           # blocks until work available
                results[idx] = transform(make_koina_request(js, model_url))
            end
        end
        return nothing
    end

    # ───────────────── launch the pool of workers ─────────────────────
    tasks = [Threads.@spawn worker() for _ in 1:min(concurrency, max(n, 1))]
    foreach(fetch, tasks)                       # wait for all workers (rethrows errors)
    return results
end


"""
    koina_batch_results(model, data, model_url; batch_size = 1000, concurrency = 24) -> Vector{KoinaBatchResult}

Predictions for the rows of `data` from the active `AbstractKoinaClient`, one parsed result per `batch_size` rows.
Clients that can produce parsed results directly (`SyntheticKoinaClient`) skip the JSON round trip; every other
client goes through `prepare_koina_batch` -> `make_koina_batch_requests` -> `parse_koina_batch`.
"""
koina_batch_results(model::KoinaModelType, data::DataFrame, model_url::String;
                    batch_size::Int = 1000, concurrency::Int = 24) =
    koina_batch_results(current_koina_client(), model, data, model_url, batch_size, concurrency)

koina_batch_results(::AbstractKoinaClient, model::KoinaModelType, data::DataFrame, model_url::String,
                    batch_size::Int, concurrency::Int) =
    koina_batch_results_json(model, data, model_url, batch_size, concurrency)

function koina_batch_results_json(model::KoinaModelType, data::DataFrame, model_url::String,
                                  batch_size::Int, concurrency::Int)
    json_batches = prepare_koina_batch(model, data; batch_size = batch_size)
    # Parse in the request workers (threaded), so the response Dict is dropped as soon as it is decoded.
    parsed = make_koina_batch_requests(json_batches, model_url; concurrency = concurrency,
                                       transform = response -> parse_koina_batch(model, response))
    return [p for p in parsed]
end
