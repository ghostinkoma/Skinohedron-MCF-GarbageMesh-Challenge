@echo off
chcp 65001 >nul
echo ========================================
echo  Scatter-Connect LM - PC Training
echo ========================================
echo.

REM --- Check Python ---
python --version >nul 2>&1
if errorlevel 1 (
    echo [ERROR] Python が見つかりません。
    echo         https://www.python.org からインストールしてください。
    pause
    exit /b 1
)

REM --- Install dependencies ---
echo [1/3] 依存ライブラリを確認 ...
python -m pip install -q "numpy>=1.24"
if errorlevel 1 (
    echo [ERROR] pip install に失敗しました。
    pause
    exit /b 1
)

REM --- Fetch corpus ---
echo.
echo [2/3] 青空文庫からコーパスをダウンロードします
echo       (初回は数分かかります。途中で中断しても再開できます)
echo.
python fetch_corpus.py
if errorlevel 1 (
    echo [ERROR] コーパスのダウンロードに失敗しました。
    pause
    exit /b 1
)

REM --- Train model ---
echo.
echo [3/3] モデルを学習します
echo       (D=192 / 80000ステップ / 目安15〜60分)
echo.
python train_scatter.py
if errorlevel 1 (
    echo [ERROR] 学習に失敗しました。
    pause
    exit /b 1
)

echo.
echo ========================================
echo  完了! model-scatter.npz をラズパイへ転送してください。
echo.
echo  例 (SCP):
echo    scp model-scatter.npz pi@192.168.1.108:/home/pi/scatter-lm/
echo.
echo  または WinSCP / FileZilla などのSFTPツールで転送できます。
echo ========================================
pause
