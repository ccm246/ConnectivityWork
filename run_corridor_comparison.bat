@echo off
cd /d "%~dp0"

(
    echo Preparing no-corridor resistance grids from existing files...
    Rscript PAI_WWF_corridor_comparison.R prep
    if errorlevel 1 exit /b 1

    echo Running no-corridor Circuitscape calculations...
    cd /d "%~dp0WWF_PAI_outputs_all_years_nocorridors"
    julia -t auto run_nocorridors_circuitscape.jl
    if errorlevel 1 exit /b 1

    echo Comparing corridor and no-corridor results...
    cd /d "%~dp0"
    Rscript PAI_WWF_corridor_comparison.R results
) > "%~dp0corridor_comparison.log" 2>&1
