@echo off
rem Copyright 2026 Washington University
rem
rem This file is part of Pioneer.jl and is licensed under the
rem Washington University non-commercial research license.
rem See the LICENSE file in the project root for full terms.
setlocal enabledelayedexpansion

if "%JULIA_NUM_THREADS%"=="" set JULIA_NUM_THREADS=auto

set SCRIPT_DIR=%~dp0
if not defined PIONEER_VERSION (
    if exist "%SCRIPT_DIR%VERSION" (
        set /p PIONEER_VERSION=<"%SCRIPT_DIR%VERSION"
    ) else (
        set "PROJECT_TOML=%SCRIPT_DIR%..\..\..\Project.toml"
        if exist "!PROJECT_TOML!" (
            for /f "tokens=2 delims=\" %%V in ('findstr /R /C:"^version *= *\".*\"" "!PROJECT_TOML!"') do (
                set "PIONEER_VERSION=%%V"
                goto version_ready
            )
        )
    )
)
if not defined PIONEER_VERSION set "PIONEER_VERSION=unknown"

:version_ready

set SUBCOMMAND=
set SUBCOMMAND_ARGS=
set VALID_COMMANDS=search build predict params-search params-build params-predict convert-raw convert-mzml convert-bruker convert-sciex
rem empirical params-empirical 

:parse_args
if "%~1"=="" goto check_subcommand
if "%~1"=="--threads" (
    if "%~2"=="" (
        echo Error: --threads requires a value
        exit /b 1
    )
    set JULIA_NUM_THREADS=%~2
    shift
    shift
    goto parse_args
)
for %%H in (--help -h -help /?) do if /I "%~1"=="%%H" goto handle_help
for %%V in (--version -V) do if /I "%~1"=="%%V" goto handle_version
if /I "%~1"=="--license" goto handle_license

rem Check for --threads=value format
echo %~1 | findstr /C:"--threads=" >nul
if !errorlevel! equ 0 (
    set THREADS_ARG=%~1
    set JULIA_NUM_THREADS=!THREADS_ARG:--threads=!
    shift
    goto parse_args
)

rem Check for unknown options before subcommand; otherwise pass through
echo %~1 | findstr /R "^-" >nul
if !errorlevel! equ 0 (
    if "%SUBCOMMAND%"=="" (
        echo Error: Unknown option %~1
        echo Use --help for usage information
        exit /b 1
    ) else (
        if "%SUBCOMMAND_ARGS%"=="" (
            set SUBCOMMAND_ARGS=%~1
        ) else (
            set SUBCOMMAND_ARGS=%SUBCOMMAND_ARGS% %~1
        )
        shift
        goto parse_args
    )
)

rem First non-option argument should be subcommand
if "%SUBCOMMAND%"=="" (
    rem Check if it's a valid subcommand
    echo %VALID_COMMANDS% | findstr /C:"%~1" >nul
    if !errorlevel! equ 0 (
        set SUBCOMMAND=%~1
    ) else (
        echo Error: Unknown subcommand '%~1'
        echo Valid subcommands: %VALID_COMMANDS%
        echo Use --help for usage information
        exit /b 1
    )
) else (
    rem All remaining arguments go to the subcommand
    if "%SUBCOMMAND_ARGS%"=="" (
        set SUBCOMMAND_ARGS=%~1
    ) else (
        set SUBCOMMAND_ARGS=%SUBCOMMAND_ARGS% %~1
    )
)
shift
goto parse_args

:handle_help
if "%SUBCOMMAND%"=="" (
    goto show_help
) else (
    if "%SUBCOMMAND_ARGS%"=="" (
        set SUBCOMMAND_ARGS=%~1
    ) else (
        set SUBCOMMAND_ARGS=%SUBCOMMAND_ARGS% %~1
    )
    shift
    goto parse_args
)


:show_help
echo Pioneer - Mass Spectrometry Data Analysis
echo Version: %PIONEER_VERSION%
echo.
echo Usage: pioneer [options] ^<subcommand^> [subcommand-args...]
echo.
echo Options:
echo   --threads N        Set number of Julia threads (default: auto)
echo   --threads=N        Alternative syntax for setting threads
echo   --help, -h         Show this help message
echo   --version, -V      Show Pioneer version
echo   --license          Show the license
echo.
echo Subcommands:
echo   search ^<params.json^>                       Perform DIA search analysis
echo   build ^<params.json^>                        Build a spectral library (alias: predict)
rem echo   empirical ^<params.json^>                    Parse spectral library
echo   params-search ^<library_path^> ^<ms_data_path^> ^<results_path^> [--params-path ^<params_out_path^>]
echo                                                 Generate search parameter template
echo                                                 Default params output path: ./search_parameters.json
echo   params-build ^<library_outpath^> ^<fasta_path^> [--params-path ^<params_out_path^>]
echo                                                 Generate library build parameter template (alias: params-predict)
echo                                                 Default params output path: ./buildspeclib_params.json
rem echo   params-empirical ^<empirical_lib_path^> ^<library_outpath^> [--params-path ^<params_out_path^>]
rem echo                                                 Generate parse parameter template
rem echo                                                 Default params output path: ./parsespeclib_params.json
echo   convert-raw ^<data_path^> [--output-dir ^<dir^>] [--skip-existing] [--threads-per-file N]
echo                                                 Convert Thermo .raw files to .arrow
echo   convert-mzml ^<data_path^> [options]
echo                                                 Convert mzML files
echo   convert-bruker ^<d_path^> [--output-dir ^<dir^>]
echo                                                 Convert Bruker timsTOF .d folders to .tdfs
echo   convert-sciex ^<wiff_path^> [--output-dir ^<dir^>]
echo                                                 Convert SCIEX .wiff/.wiff.scan runs to .scxs
echo.
echo Examples:
echo   pioneer params-build yeast.poin fasta/ --params-path build_params.json
echo   pioneer build build_params.json
echo   pioneer params-search yeast.poin data/ results/ --params-path search_params.json
echo   pioneer search search_params.json                    # Use auto threading
echo   pioneer --threads=8 search search_params.json        # Use 8 threads
echo.
echo For subcommand-specific help:
echo   pioneer ^<subcommand^> --help
echo.
call :license_notice
exit /b 0

:handle_version
if "%SUBCOMMAND%"=="" (
    goto show_version
) else (
    if "%SUBCOMMAND_ARGS%"=="" (
        set SUBCOMMAND_ARGS=%~1
    ) else (
        set SUBCOMMAND_ARGS=%SUBCOMMAND_ARGS% %~1
    )
    shift
    goto parse_args
)

:show_version
echo Pioneer version: %PIONEER_VERSION%
call :license_notice
exit /b 0

:handle_license
if "%SUBCOMMAND%"=="" (
    goto show_license
) else (
    if "%SUBCOMMAND_ARGS%"=="" (
        set SUBCOMMAND_ARGS=%~1
    ) else (
        set SUBCOMMAND_ARGS=%SUBCOMMAND_ARGS% %~1
    )
    shift
    goto parse_args
)

:show_license
rem Installed builds ship LICENSE next to this script; a source checkout has it at the repo root.
if exist "%SCRIPT_DIR%LICENSE" (
    type "%SCRIPT_DIR%LICENSE"
    exit /b 0
)
if exist "%SCRIPT_DIR%..\..\..\LICENSE" (
    type "%SCRIPT_DIR%..\..\..\LICENSE"
    exit /b 0
)
call :license_notice
echo The LICENSE file was not found next to this installation.
exit /b 1

:license_notice
echo Copyright 2026 Washington University. Licensed for non-commercial, non-clinical research
echo use not involving human subjects. Run 'pioneer --license' for the full terms.
exit /b 0

:check_subcommand
if "%SUBCOMMAND%"=="" (
    echo Error: Subcommand required
    echo Valid subcommands: %VALID_COMMANDS%
    echo Use --help for usage information
    exit /b 1
)

rem Auto-set GC threads to half of user threads (mark threads, no concurrent sweep thread)
if "%JULIA_NUM_THREADS%"=="auto" (
    set /a _THREAD_COUNT=%NUMBER_OF_PROCESSORS%
) else (
    set /a _THREAD_COUNT=%JULIA_NUM_THREADS%
)
set /a _GC_MARK_THREADS=(_THREAD_COUNT + 1) / 2
if %_GC_MARK_THREADS% LSS 1 set _GC_MARK_THREADS=1
rem No concurrent GC sweep thread (,0) for any subcommand. With one (,1), Julia 1.12 crashed intermittently
rem (SIGSEGV from GC heap corruption): first in threaded library builds, later in searches. A GC stress test
rem crashed in 17 of 91 ten-minute runs with it and in 0 of 375 without, and it gives no measurable speedup
rem (48-run search, 33 alternating runs: median 1,229 s with it, 1,228 s without).
set JULIA_NUM_GC_THREADS=%_GC_MARK_THREADS%,0

rem Map aliases to canonical executable names
if /I "%SUBCOMMAND%"=="search" set SUBCOMMAND=SearchDIA
if /I "%SUBCOMMAND%"=="predict" set SUBCOMMAND=BuildSpecLib
if /I "%SUBCOMMAND%"=="build" set SUBCOMMAND=BuildSpecLib
rem if /I "%SUBCOMMAND%"=="empirical" set SUBCOMMAND=ParseSpecLib
rem if /I "%SUBCOMMAND%"=="params-empirical" set SUBCOMMAND=GetParseSpecLibParams
if /I "%SUBCOMMAND%"=="params-search" set SUBCOMMAND=GetSearchParams
if /I "%SUBCOMMAND%"=="params-predict" set SUBCOMMAND=GetBuildLibParams
if /I "%SUBCOMMAND%"=="params-build" set SUBCOMMAND=GetBuildLibParams
if /I "%SUBCOMMAND%"=="convert-mzml" set SUBCOMMAND=convertMzML
if /I "%SUBCOMMAND%"=="convert-bruker" set SUBCOMMAND=convertBruker
if /I "%SUBCOMMAND%"=="convert-sciex" set SUBCOMMAND=convertSciex
if /I "%SUBCOMMAND%"=="convert-raw" set SUBCOMMAND=convertRaw


:run_pioneer
rem The executables are in the bin\ subdirectory
set "EXEC=%SCRIPT_DIR%bin\%SUBCOMMAND%.exe"
if "%SUBCOMMAND_ARGS%"=="" (
    "%EXEC%"
) else (
    "%EXEC%" %SUBCOMMAND_ARGS%
)
