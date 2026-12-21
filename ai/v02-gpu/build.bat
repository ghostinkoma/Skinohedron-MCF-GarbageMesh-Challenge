@echo off
setlocal
echo ========================================
echo  Scatter-Connect LM v02 build - GTX 660
echo ========================================

set "VSWHERE=%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe"
set "CUDA_ROOT=%ProgramFiles%\NVIDIA GPU Computing Toolkit\CUDA"
set "NVCC="
if exist "%CUDA_ROOT%\v10.2\bin\nvcc.exe" set "NVCC=%CUDA_ROOT%\v10.2\bin\nvcc.exe"
if not defined NVCC (
    echo [WARN] CUDA 10.2 not found. sm_30 needs CUDA 10.2 or older.
    goto cpu_build
)
echo [INFO] nvcc: %NVCC%

rem ---- CUDA 10.2 supports only VS 2015-2019 as host compiler ----
set "VS2019="
if exist "%VSWHERE%" (
    for /f "usebackq delims=" %%i in (`"%VSWHERE%" -version [16.0^,17.0^) -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath`) do set "VS2019=%%i"
)
if not defined VS2019 (
    echo [WARN] Visual Studio 2019 C++ tools not found.
    echo        CUDA 10.2 cannot use newer VS. Install "Build Tools for VS 2019"
    echo        with "Desktop development with C++" for a GPU build.
    goto cpu_build
)
echo [INFO] Loading VS 2019 environment from %VS2019%
call "%VS2019%\VC\Auxiliary\Build\vcvars64.bat" >nul

echo [INFO] Building train_core.exe with CUDA sm_30 ...
"%NVCC%" -O3 -arch=sm_30 -Xcompiler /openmp,/wd4819 -o train_core.exe src\train_core.cu
if errorlevel 1 (
    echo [WARN] CUDA build failed. Falling back to CPU build.
    goto cpu_build
)
echo [OK]   train_core.exe built - CUDA sm_30 + OpenMP
goto java_build

:cpu_build
where cl >nul 2>&1
if not errorlevel 1 goto do_cpu
if not exist "%VSWHERE%" goto no_cl
for /f "usebackq delims=" %%i in (`"%VSWHERE%" -latest -products * -property installationPath`) do set "VSDIR=%%i"
if not defined VSDIR goto no_cl
echo [INFO] Loading MSVC environment from %VSDIR%
call "%VSDIR%\VC\Auxiliary\Build\vcvars64.bat" >nul
where cl >nul 2>&1
if errorlevel 1 goto no_cl
:do_cpu
echo [INFO] CPU-only build with cl.exe ...
cl /nologo /O2 /openmp /EHsc /TP /Fetrain_core.exe src\train_core.cu
if errorlevel 1 (
    echo [FAIL] CPU build failed.
    goto done
)
echo [OK]   train_core.exe built - CPU / OpenMP
goto java_build

:no_cl
echo [FAIL] cl.exe not found. Install Visual Studio C++ build tools.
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
