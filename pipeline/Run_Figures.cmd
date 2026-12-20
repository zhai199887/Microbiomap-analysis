@echo off
setlocal
cd /d "%~dp0" || exit /b 1
if defined RSCRIPT goto run
for %%R in (Rscript.exe) do set "RSCRIPT=%%~$PATH:R"
if defined RSCRIPT goto run
for %%H in (HKCU HKLM) do (
  for /f "tokens=2,*" %%A in ('reg query "%%H\SOFTWARE\R-core\R" /v InstallPath 2^>nul') do (
    if exist "%%B\bin\Rscript.exe" set "RSCRIPT=%%B\bin\Rscript.exe"
  )
)
if not defined RSCRIPT (
  echo Rscript.exe was not found. Install R 4.5.2 or set RSCRIPT to its full path.
  goto failed
)
:run
"%RSCRIPT%" --vanilla --encoding=UTF-8 "%~dp0Run_Figures.R"
if errorlevel 1 goto failed
exit /b 0
:failed
echo Review the error above and see README.md.
pause
exit /b 1
