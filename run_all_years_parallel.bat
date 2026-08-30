@echo off
cd /d "%~dp0"

(
    echo Preparing landscapes and HFP years with two parallel workers...
    Rscript PAI_WWF_workflow_parallel.R prep
    if errorlevel 1 exit /b 1

    echo Running Circuitscape...
    cd /d "%~dp0WWF_PAI_outputs_all_years"
    julia -t auto run_all_circuitscape.jl
    if errorlevel 1 exit /b 1

    echo Processing Circuitscape results...
    cd /d "%~dp0"
    Rscript PAI_WWF_workflow_parallel.R results
) > "%~dp0workflow_all_years_parallel.log" 2>&1
