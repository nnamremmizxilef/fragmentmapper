; Inno Setup script for the Windows standalone installer (FragmentMapper-0.1.0-Setup.exe).
; Build after PyInstaller:  iscc packaging\installer.iss
#define AppVersion "0.1.0"

[Setup]
AppId={{8E4C7A1F-5D2B-4E91-B63A-9C1D7F2E8B40}
AppName=FragmentMapper
AppVersion={#AppVersion}
AppPublisher=FragmentMapper Contributors
DefaultDirName={autopf}\FragmentMapper
DefaultGroupName=FragmentMapper
OutputDir=..\dist
OutputBaseFilename=FragmentMapper-{#AppVersion}-Setup
SetupIconFile=icon.ico
UninstallDisplayIcon={app}\FragmentMapper.exe
Compression=lzma2
SolidCompression=yes
PrivilegesRequiredOverridesAllowed=dialog
ArchitecturesInstallIn64BitMode=x64compatible

[Files]
Source: "..\dist\FragmentMapper\*"; DestDir: "{app}"; Flags: recursesubdirs ignoreversion

[Icons]
Name: "{group}\FragmentMapper"; Filename: "{app}\FragmentMapper.exe"
Name: "{autodesktop}\FragmentMapper"; Filename: "{app}\FragmentMapper.exe"; Tasks: desktopicon

[Tasks]
Name: "desktopicon"; Description: "Create a desktop shortcut"; GroupDescription: "Additional shortcuts:"

[Run]
Filename: "{app}\FragmentMapper.exe"; Description: "Launch FragmentMapper"; Flags: nowait postinstall skipifsilent
