@echo off
setlocal
echo ========================================
echo  Scatter-Connect LM v02 build - GTX 660
echo ========================================

rem ---- MSVC environment: nvcc needs cl.exe as host compiler ----
where cl >nul 2>&1
if not errorlevel 1 goto have_cl
set "VSWHERE=%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe"
if not exist "%VSWHERE%" goto no_cl
for /f "usebackq delims=" %%i in (`"%VSWHERE%" -latest -products * -property installationPath`) do set "VSDIR=%%i"
if not defined VSDIR goto no_cl
if not exist "%VSDIR%\VC\Auxiliary\Build\vcvars64.bat" goto no_cl
echo [INFO] Loading MSVC environment from %VSDIR%
call "%VSDIR%\VC\Auxiliary\Build\vcvars64.bat" >nul
where cl >nul 2>&1
if errorlevel 1 goto no_cl
:have_cl
echo [INFO] cl.exe found

rem ---- pick nvcc: sm_30 needs CUDA 10.2 or older ----
set "CUDA_ROOT=%ProgramFiles%\NVIDIA GPU Computing Toolkit\CUDA"
set "NVCC="
if exist "%CUDA_ROOT%\v10.2\bin\nvcc.exe" set "NVCC=%CUDA_ROOT%\v10.2\bin\nvcc.exe"
if not defined NVCC (
    echo [WARN] CUDA 10.2 not found. sm_30 needs CUDA 10.2 or older.
    goto cpu_build
)
echo [INFO] nvcc: %NVCC%

echo [INFO] Building train_core.exe with CUDA sm_30 ...
"%NVCC%" -O3 -arch=sm_30 -Xcompiler "/openmp" -o train_core.exe src\train_core.cu
if errorlevel 1 (
    echo [WARN] CUDA build failed. Falling back to CPU build.
    goto cpu_build
)
echo [OK]   train_core.exe built - CUDA sm_30 + OpenMP
goto java_build

:cpu_build
echo [INFO] CPU-only build with cl.exe ...
cl /nologo /O2 /openmp /EHsc /TP /Fetrain_core.exe src\train_core.cu
if errorlevel 1 (
    echo [FAIL] CPU build failed.
    goto done
)
echo [OK]   train_core.exe built - CPU / OpenMP
goto java_build

:no_cl
echo [FAIL] cl.exe not found. Install "Build Tools for Visual Studio 2019"
echo        with "Desktop development with C++", then re-run.
goto done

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
echo [OK]   TrainApp compiled - bin\TrainApp.class
echo.
echo Build complete. Run: run.bat

:done
endlocal
pause
