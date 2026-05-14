[Setup]
AppName=DFT Publication Studio
AppVersion=0.1.0
DefaultDirName={localappdata}\Programs\DFT Publication Studio
DefaultGroupName=DFT Publication Studio
PrivilegesRequired=lowest
OutputDir=dist
OutputBaseFilename=DFT-Studio-Windows
DisableProgramGroupPage=yes
DisableWelcomePage=yes
[Files]
Source: "dist\DFT-Studio\*"; DestDir: "{app}"; Flags: recursesubdirs createallsubdirs
[Icons]
Name: "{userprograms}\DFT Publication Studio"; Filename: "{app}\DFT-Studio.exe"
Name: "{userdesktop}\DFT Publication Studio"; Filename: "{app}\DFT-Studio.exe"
