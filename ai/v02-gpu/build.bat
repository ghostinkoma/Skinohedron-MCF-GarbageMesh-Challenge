@echo off
setlocal
echo ========================================
echo  Scatter-Connect LM v02 build (GTX 660)
echo ========================================

:: ---- CUDA build (nvcc, sm_30 Kepler) ----
where nvcc >nul 2>&1
if errorlevel 1 (
    echo [WARN] nvcc not found on PATH.
    echo        Install CUDA Toolkit 11.x  (12.x dropped Kepler/sm_30 support^)
    echo        then re-run this script.
    goto cpu_build
)
echo [INFO] Building train_core.exe with CUDA sm_30 ...
nvcc -O3 -arch=sm_30 -Xcompiler "/openmp" -o train_core.exe src\train_core.cu
if errorlevel 1 (
    echo [WARN] CUDA build failed; falling back to CPU build.
    goto cpu_build
)
echo [OK]   train_core.exe built (CUDA sm_30 + OpenMP)
goto java_build

:cpu_build
echo [INFO] Trying CPU-only build with cl.exe (MSVC) ...
where cl >nul 2>&1
if errorlevel 1 (
    echo [FAIL] cl.exe also not found.  Open "x64 Native Tools Command Prompt"
    echo        (or install Build Tools for Visual Studio) and re-run.
    goto done
)
cl /O2 /openmp /EHsc /TP /Fetrain_core.exe src\train_core.cu
if errorlevel 1 ( echo [FAIL] CPU build failed. && goto done )
echo [OK]   train_core.exe built (CPU / OpenMP)

:java_build
echo.
echo [INFO] Compiling TrainApp.java ...
where javac >nul 2>&1
if errorlevel 1 (
    echo [WARN] javac not found.  Install JDK 8+ and add it to PATH.
    goto done
)
if not exist bin mkdir bin
javac -encoding UTF-8 -d bin ui\TrainApp.java
if errorlevel 1 ( echo [FAIL] Java compile failed. && goto done )
echo [OK]   TrainApp compiled -> bin\TrainApp.class
echo.
echo Build complete.  Run:  run.bat

:done
endlocal
pause
