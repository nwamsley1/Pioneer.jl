# ©2026 Washington University
#
# This file is part of Pioneer.jl and is licensed under the
# Washington University non-commercial research license.
# See the LICENSE file in the project root for full terms.

# convertMzML: SCIEX mzML (msConvert of a .wiff / .wiff2) is recognised from the header, converted with one warning,
# and its .arrow labelled so SearchDIA repeats the warning. Also: m/z and intensity arrays of different precision
# (msConvert's default, 64-bit m/z with 32-bit intensities) decode correctly.

using Test, Arrow, Base64, CodecZlib
using Pioneer: sciex_mzml_source, sciex_mzml_warning, readMzML, warn_sciex_mzml

_b64(x) = base64encode(transcode(ZlibCompressor, collect(reinterpret(UInt8, x))))

function _mzml(path; sciex::Bool)
    src = sciex ?
        """<sourceFile id="WIFF" name="run1.wiff" location="file:///data">
             <cvParam cvRef="MS" accession="MS:1000770" name="WIFF nativeID format" value=""/>
             <cvParam cvRef="MS" accession="MS:1000562" name="ABI WIFF format" value=""/>
           </sourceFile>""" :
        """<sourceFile id="RAW1" name="run1.raw" location="file:///data">
             <cvParam cvRef="MS" accession="MS:1000768" name="Thermo nativeID format" value=""/>
           </sourceFile>"""
    spec(i, ms, extra) = """
      <spectrum index="$(i-1)" id="scan=$i" defaultArrayLength="3">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="$ms"/>
        <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
        <scanList count="1"><scan>
          <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="$(0.01i)" unitName="minute"/>
          <scanWindowList count="1"><scanWindow>
            <cvParam cvRef="MS" accession="MS:1000501" name="scan window lower limit" value="100"/>
            <cvParam cvRef="MS" accession="MS:1000500" name="scan window upper limit" value="1500"/>
          </scanWindow></scanWindowList>
        </scan></scanList>
        $extra
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/>
            <cvParam cvRef="MS" accession="MS:1000574" name="zlib compression" value=""/>
            <cvParam cvRef="MS" accession="MS:1000514" name="m/z array" value=""/>
            <binary>$(_b64(Float64[200.5, 300.25, 400.125]))</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000521" name="32-bit float" value=""/>
            <cvParam cvRef="MS" accession="MS:1000574" name="zlib compression" value=""/>
            <cvParam cvRef="MS" accession="MS:1000515" name="intensity array" value=""/>
            <binary>$(_b64(Float32[5, 50, 20]))</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>"""
    prec = """<precursorList count="1"><precursor><isolationWindow>
          <cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="500"/>
          <cvParam cvRef="MS" accession="MS:1000828" name="isolation window lower offset" value="5"/>
          <cvParam cvRef="MS" accession="MS:1000829" name="isolation window upper offset" value="5"/>
        </isolationWindow></precursor></precursorList>"""
    write(path, """<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <fileDescription><sourceFileList count="1">
    $src
  </sourceFileList></fileDescription>
  <run id="run1">
    <spectrumList count="2">
$(spec(1, 1, ""))
$(spec(2, 2, prec))
    </spectrumList>
  </run>
</mzML>
""")
    path
end

@testset "mzML SCIEX source" begin
    d = mktempdir()
    sx = _mzml(joinpath(d, "sx.mzML"); sciex = true)
    th = _mzml(joinpath(d, "th.mzML"); sciex = false)
    @test sciex_mzml_source(sx)
    @test !sciex_mzml_source(th)

    # mixed precision decodes, and the SCIEX label goes into the .arrow metadata
    a = joinpath(d, "sx.arrow")
    readMzML(sx, a, true; metadata = Dict("source_vendor" => "sciex", "source_format" => "mzML"))
    t = Arrow.Table(a)
    @test collect(t[:mz_array][2]) ≈ Float32[200.5, 300.25, 400.125]
    @test collect(t[:intensity_array][2]) == Float32[5, 50, 20]
    @test Arrow.getmetadata(t)["source_vendor"] == "sciex"
    b = joinpath(d, "th.arrow")
    readMzML(th, b, true)
    @test Arrow.getmetadata(Arrow.Table(b)) === nothing

    w = sciex_mzml_warning(["sx"])
    @test occursin("fewer identifications", w) && occursin("ZT Scan DIA", w) && occursin(".wiff.scan", w) &&
          occursin("sub-optimal", w)
    @test occursin("1 SCIEX run(s) come from mzML (sx)", w)
    @test warn_sciex_mzml([a, b]) == ["sx"]
    @test isempty(warn_sciex_mzml([b]))
end
