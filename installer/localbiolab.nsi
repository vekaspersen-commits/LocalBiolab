; LocalBiolab Windows Installer Script (NSIS Modern UI 2)
; Built via `makensis installer/localbiolab.nsi` (run from installer/ or via installer/build.sh)

Unicode true

!define APP_NAME "LocalBiolab"
!define APP_VERSION "1.0.2"
!define APP_PUBLISHER "LocalBiolab Contributors"
!define OUT_FILE "dist\LocalBiolab-Setup-${APP_VERSION}.exe"
!define UNINSTALL_REG_KEY "Software\Microsoft\Windows\CurrentVersion\Uninstall\${APP_NAME}"

!include "MUI2.nsh"
!include "x64.nsh"

Name "${APP_NAME} ${APP_VERSION}"
OutFile "${OUT_FILE}"
InstallDir "$PROGRAMFILES64\${APP_NAME}"
InstallDirRegKey HKLM "Software\${APP_NAME}" "InstallDir"
RequestExecutionLevel admin
SetCompressor /solid lzma
ShowInstDetails show
ShowUninstDetails show

; --- Modern UI 2 Visual Branding ---
!define MUI_ABORTWARNING
!define MUI_ICON "assets\localbiolab.ico"
!define MUI_UNICON "assets\localbiolab.ico"
!define MUI_WELCOMEFINISHPAGE_BITMAP "assets\wizard-sidebar.bmp"
!define MUI_UNWELCOMEFINISHPAGE_BITMAP "assets\wizard-sidebar.bmp"
!define MUI_HEADERIMAGE
!define MUI_HEADERIMAGE_BITMAP "assets\wizard-header.bmp"
!define MUI_HEADERIMAGE_RIGHT

!define MUI_WELCOMEPAGE_TITLE "Welcome to ${APP_NAME} Setup"
!define MUI_WELCOMEPAGE_TEXT "${APP_NAME} is a local-first, beginner-friendly desktop workbench for building and running bioinformatics pipelines.$\r$\n$\r$\nThis wizard will install ${APP_NAME} and check that Windows Subsystem for Linux (WSL2) is enabled so isolated Python and Pixi bioinformatics environments can run cleanly on your PC.$\r$\n$\r$\nBioinformatics tools are downloaded on demand inside the app—only what you choose to install.$\r$\n$\r$\nClick Next to continue."

!define MUI_FINISHPAGE_RUN "$WINDIR\explorer.exe"
!define MUI_FINISHPAGE_RUN_PARAMETERS '$\"$INSTDIR\LocalBiolab.exe$\"'
!define MUI_FINISHPAGE_RUN_TEXT "Launch ${APP_NAME} now (completes Python & Pixi setup)"

; --- Wizard Pages ---
!insertmacro MUI_PAGE_WELCOME
!insertmacro MUI_PAGE_LICENSE "LICENSE.txt"
!insertmacro MUI_PAGE_COMPONENTS
!insertmacro MUI_PAGE_DIRECTORY
!insertmacro MUI_PAGE_INSTFILES
!insertmacro MUI_PAGE_FINISH

; --- Uninstaller Pages ---
!insertmacro MUI_UNPAGE_CONFIRM
!insertmacro MUI_UNPAGE_INSTFILES

!insertmacro MUI_LANGUAGE "English"

; --- Version Metadata ---
VIProductVersion "1.0.2.0"
VIAddVersionKey /LANG=${LANG_ENGLISH} "ProductName" "${APP_NAME}"
VIAddVersionKey /LANG=${LANG_ENGLISH} "ProductVersion" "${APP_VERSION}"
VIAddVersionKey /LANG=${LANG_ENGLISH} "CompanyName" "${APP_PUBLISHER}"
VIAddVersionKey /LANG=${LANG_ENGLISH} "FileDescription" "${APP_NAME} Windows Setup Wizard"
VIAddVersionKey /LANG=${LANG_ENGLISH} "FileVersion" "${APP_VERSION}"
VIAddVersionKey /LANG=${LANG_ENGLISH} "LegalCopyright" "Copyright (c) 2026 Victor Emil Kaspersen (GNU GPL-3.0 / Dual Commercial)"

; --- Sections ---
Section "${APP_NAME} Core (Required)" SecCore
    SectionIn RO

    SetOutPath "$INSTDIR"
    File /r "stage\*.*"
    Delete "$INSTDIR\preinstall_selection.txt"

    WriteUninstaller "$INSTDIR\Uninstall.exe"

    WriteRegStr HKLM "Software\${APP_NAME}" "InstallDir" "$INSTDIR"
    WriteRegStr HKLM "${UNINSTALL_REG_KEY}" "DisplayName" "${APP_NAME}"
    WriteRegStr HKLM "${UNINSTALL_REG_KEY}" "DisplayVersion" "${APP_VERSION}"
    WriteRegStr HKLM "${UNINSTALL_REG_KEY}" "Publisher" "${APP_PUBLISHER}"
    WriteRegStr HKLM "${UNINSTALL_REG_KEY}" "DisplayIcon" "$INSTDIR\assets\localbiolab.ico"
    WriteRegStr HKLM "${UNINSTALL_REG_KEY}" "UninstallString" '"$INSTDIR\Uninstall.exe"'
    WriteRegStr HKLM "${UNINSTALL_REG_KEY}" "InstallLocation" "$INSTDIR"
    WriteRegDWORD HKLM "${UNINSTALL_REG_KEY}" "NoModify" 1
    WriteRegDWORD HKLM "${UNINSTALL_REG_KEY}" "NoRepair" 1

    ; Check whether WSL2 is already enabled on this Windows machine
    DetailPrint "Checking Windows Subsystem for Linux (WSL2) status..."
    ${If} ${RunningX64}
        ${DisableX64FSRedirection}
    ${EndIf}

    nsExec::Exec '"$SYSDIR\wsl.exe" --status'
    Pop $0

    ${If} $0 != 0
        DetailPrint "WSL2 is not enabled yet. Enabling WSL2 (this may take a minute)..."
        nsExec::ExecToLog '"$SYSDIR\wsl.exe" --install --no-distribution'
        Pop $1
        DetailPrint "WSL2 enable command finished with code $1."

        ; Re-check if WSL2 is immediately usable or requires a Windows reboot
        nsExec::Exec '"$SYSDIR\wsl.exe" --status'
        Pop $2
        ${If} $2 != 0
            WriteRegStr HKCU "Software\Microsoft\Windows\CurrentVersion\RunOnce" "LocalBiolabFirstRun" '"$INSTDIR\LocalBiolab.exe"'
            SetRebootFlag true
            DetailPrint "A Windows restart is required before LocalBiolab finishes Python & Pixi setup."
        ${EndIf}
    ${Else}
        DetailPrint "WSL2 is already enabled."
    ${EndIf}

    ${If} ${RunningX64}
        ${EnableX64FSRedirection}
    ${EndIf}
SectionEnd

Section "Desktop Shortcut" SecDesktop
    SetShellVarContext all
    CreateShortcut "$DESKTOP\${APP_NAME}.lnk" "$INSTDIR\LocalBiolab.exe" "" "$INSTDIR\assets\localbiolab.ico" 0
SectionEnd

Section "Start Menu Shortcuts" SecStartMenu
    SetShellVarContext all
    CreateDirectory "$SMPROGRAMS\${APP_NAME}"
    CreateShortcut "$SMPROGRAMS\${APP_NAME}\${APP_NAME}.lnk" "$INSTDIR\LocalBiolab.exe" "" "$INSTDIR\assets\localbiolab.ico" 0
    CreateShortcut "$SMPROGRAMS\${APP_NAME}\Setup or Repair Environment.lnk" "$INSTDIR\LocalBiolab.exe" "--setup" "$INSTDIR\assets\localbiolab.ico" 0
    CreateShortcut "$SMPROGRAMS\${APP_NAME}\How to Use LocalBiolab.lnk" "$INSTDIR\HOW_TO_USE.md"
    CreateShortcut "$SMPROGRAMS\${APP_NAME}\Adding Custom Tools Guide.lnk" "$INSTDIR\ADDING_TOOLS.md"
    CreateShortcut "$SMPROGRAMS\${APP_NAME}\License.lnk" "$INSTDIR\LICENSE.md"
    CreateShortcut "$SMPROGRAMS\${APP_NAME}\Uninstall ${APP_NAME}.lnk" "$INSTDIR\Uninstall.exe" "" "$INSTDIR\assets\localbiolab.ico" 0
SectionEnd

!include "generated_tool_sections.nsh"

Section /o "Right-click 'Open with ${APP_NAME}' for .yaml files" SecYamlMenu
    WriteRegStr HKCR "SystemFileAssociations\.yaml\shell\OpenWithLocalBiolab" "" "Open with ${APP_NAME}"
    WriteRegStr HKCR "SystemFileAssociations\.yaml\shell\OpenWithLocalBiolab" "Icon" "$INSTDIR\LocalBiolab.exe"
    WriteRegStr HKCR "SystemFileAssociations\.yaml\shell\OpenWithLocalBiolab\command" "" '"$INSTDIR\LocalBiolab.exe" "%1"'
SectionEnd

; --- Section Descriptions ---
!insertmacro MUI_FUNCTION_DESCRIPTION_BEGIN
    !insertmacro MUI_DESCRIPTION_TEXT ${SecCore} "Installs the ${APP_NAME} desktop workbench, modular bioinformatics tool manifests, starter presets, and automatic WSL2 + Python + Pixi launcher."
    !insertmacro MUI_DESCRIPTION_TEXT ${SecDesktop} "Adds a ${APP_NAME} shortcut to your Desktop."
    !insertmacro MUI_DESCRIPTION_TEXT ${SecStartMenu} "Adds ${APP_NAME} shortcuts (including environment repair and uninstall) to the Start Menu."
    !insertmacro MUI_DESCRIPTION_TEXT ${SecYamlMenu} "Optional: adds an 'Open with ${APP_NAME}' item to the right-click menu for .yaml files without changing your default .yaml editor."
!include "generated_tool_descriptions.nsh"
!insertmacro MUI_FUNCTION_DESCRIPTION_END

; --- Uninstaller ---
Section "Uninstall"
    SetShellVarContext all
    Delete "$DESKTOP\${APP_NAME}.lnk"
    Delete "$SMPROGRAMS\${APP_NAME}\${APP_NAME}.lnk"
    Delete "$SMPROGRAMS\${APP_NAME}\Setup or Repair Environment.lnk"
    Delete "$SMPROGRAMS\${APP_NAME}\How to Use LocalBiolab.lnk"
    Delete "$SMPROGRAMS\${APP_NAME}\Adding Custom Tools Guide.lnk"
    Delete "$SMPROGRAMS\${APP_NAME}\License.lnk"
    Delete "$SMPROGRAMS\${APP_NAME}\Uninstall ${APP_NAME}.lnk"
    RMDir "$SMPROGRAMS\${APP_NAME}"

    DeleteRegKey HKCR "SystemFileAssociations\.yaml\shell\OpenWithLocalBiolab"
    DeleteRegKey HKLM "${UNINSTALL_REG_KEY}"
    DeleteRegKey HKLM "Software\${APP_NAME}"
    DeleteRegValue HKCU "Software\Microsoft\Windows\CurrentVersion\RunOnce" "LocalBiolabFirstRun"

    RMDir /r "$INSTDIR"

    MessageBox MB_YESNO|MB_ICONQUESTION "Do you also want to remove the dedicated ${APP_NAME} WSL2 environment and cached bioinformatics tools?" IDNO skip_wsl_remove
    ${If} ${RunningX64}
        ${DisableX64FSRedirection}
    ${EndIf}
    nsExec::Exec '"$SYSDIR\wsl.exe" --unregister ${APP_NAME}'
    Pop $0
    ${If} ${RunningX64}
        ${EnableX64FSRedirection}
    ${EndIf}
    RMDir /r "$LOCALAPPDATA\${APP_NAME}"
skip_wsl_remove:
SectionEnd
