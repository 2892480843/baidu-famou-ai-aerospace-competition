@echo off
rem GUI launcher - double-click to start the scoring GUI.
rem Tries pythonw first (no console window), falls back to python / py.
cd /d "%~dp0"
where pythonw >nul 2>nul && (start "" pythonw -X utf8 gui.py & exit /b 0)
where python >nul 2>nul && (start "" python -X utf8 gui.py & exit /b 0)
where py >nul 2>nul && (start "" py -X utf8 gui.py & exit /b 0)
echo [ERROR] Python not found. Install Python 3.10+ and check "Add to PATH".
echo Download: https://www.python.org/downloads/
pause
