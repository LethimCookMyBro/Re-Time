@echo off
setlocal
pushd "%~dp0" || exit /b 1
where node.exe >nul 2>&1 || (echo Install Node.js 22.13+ first. & exit /b 1)
if not exist node_modules\.bin\vite.cmd (
  call npm.cmd ci
  if errorlevel 1 exit /b 1
)
if not exist dist\index.html (
  call npm.cmd run build
  if errorlevel 1 exit /b 1
)
echo.
echo CHRONOS-X: open http://127.0.0.1:4178 in your browser.
echo Press Ctrl+C to stop the local server.
call npm.cmd run preview -- --host 127.0.0.1 --port 4178 --strictPort
exit /b %ERRORLEVEL%

