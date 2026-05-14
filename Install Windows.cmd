@echo off
cd /d "%~dp0"
set "DFT_ENV=%LOCALAPPDATA%\DFT Publication Studio\runtime"
py -3.11 -m venv "%DFT_ENV%" || goto failed
"%DFT_ENV%\Scripts\python.exe" -m pip install . || goto failed
powershell -NoProfile -Command "$ws=New-Object -ComObject WScript.Shell; $s=$ws.CreateShortcut([IO.Path]::Combine([Environment]::GetFolderPath('Desktop'),'DFT Publication Studio.lnk')); $s.TargetPath=[IO.Path]::Combine($env:DFT_ENV,'Scripts','dft-studio.exe'); $s.Save()"
start "" "%DFT_ENV%\Scripts\dft-studio.exe"
exit /b
:failed
echo Installation requires Python 3.11 and internet access.
pause
exit /b 1
