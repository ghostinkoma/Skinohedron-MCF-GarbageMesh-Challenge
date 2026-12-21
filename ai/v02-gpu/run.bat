@echo off
:: Run from project root (same folder as train_core.exe)
where java >nul 2>&1
if errorlevel 1 (
    echo java not found on PATH.  Install JDK 8+ and retry.
    pause
    exit /b 1
)
if not exist bin\TrainApp.class (
    echo bin\TrainApp.class not found.  Run build.bat first.
    pause
    exit /b 1
)
java -cp bin TrainApp
