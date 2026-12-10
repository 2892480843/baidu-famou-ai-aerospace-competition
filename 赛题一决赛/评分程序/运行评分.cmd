@echo off
rem Command-line scoring - double-click to run full scoring (window stays open).
rem Or pass arguments, e.g.:  --selftest
chcp 65001 >nul
cd /d "%~dp0"
where python >nul 2>nul || goto nopy
python -X utf8 evaluate.py %*
goto done
:nopy
where py >nul 2>nul || goto fatal
py -X utf8 evaluate.py %*
goto done
:fatal
echo [ERROR] Python not found. Install Python 3.10+ and check "Add to PATH".
:done
pause
