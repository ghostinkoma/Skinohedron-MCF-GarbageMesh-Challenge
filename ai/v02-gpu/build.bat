@echo off
setlocal
echo ========================================
echo  Scatter-Connect LM v02 build (GTX 660)
echo ========================================

:: CUDA 11.x は sm_30 (Kepler) に対応。12.x は非対応。
:: CUDA 11.8 が既定パスに存在すれば優先して使う。
set NVCC11=C:\Program Files\NVIDIA GPU Computing Toolkit\CUDA\v11.8\bin\nvcc.exe
if exist "%NVCC11%" (
    set NVCC="%NVCC11%"
    echo [INFO] CUDA 11.8 found at %NVCC11%
) else (
    set NVCC=nvcc
    echo [INFO] Using nvcc from PATH
)

%NVCC% --version 2>&1 | findstr /i "release" >nul
if errorlevel 1 (
    echo [WARN] nvcc not usable. Falling back to CPU build.
    goto cpu_build
)

echo [INFO] Building train_core.exe with CUDA sm_30 ...
%NVCC% -O3 -arch=sm_30 -Xcompiler "/openmp" -o train_core.exe src\train_core.cu
if errorlevel 1 (
    echo [WARN] CUDA build failed. Falling back to CPU build.
    goto cpu_build
)
echo [OK]   train_core.exe built (CUDA sm_30 + OpenMP)
goto java_build

:cpu_build
echo [INFO] Trying CPU-only build with cl.exe (MSVC) ...
where cl >nul 2>&1
if errorlevel 1 (
    echo [FAIL] cl.exe not found.
    echo        Open "x64 Native Tools Command Prompt for VS" and re-run.
    goto done
)
cl /O2 /openmp /EHsc /TP /Fetrain_core.exe src\train_core.cu
if errorlevel 1 (
    echo [FAIL] CPU build failed.
    goto done
)
echo [OK]   train_core.exe built (CPU / OpenMP)

:java_build
echo.
echo [INFO] Compiling TrainApp.java ...
where javac >nul 2>&1
if errorlevel 1 (
    echo [WARN] javac not found. Install JDK 8+ and add to PATH.
    goto done
)
if not exist bin mkdir bin
javac -encoding UTF-8 -d bin ui\TrainApp.java
if errorlevel 1 (
    echo [FAIL] Java compile failed.
    goto done
)
echo [OK]   TrainApp compiled -> bin\TrainApp.class
echo.
echo Build complete.  Run:  run.bat

:done
endlocal
pause
