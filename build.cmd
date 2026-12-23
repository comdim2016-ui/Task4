@echo off
setlocal
pushd "%~dp0" || exit /b 1
where cl >nul 2>nul
if errorlevel 1 (
    for /f "usebackq tokens=*" %%i in (`"%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe" -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath`) do call "%%i\VC\Auxiliary\Build\vcvars64.bat"
)
cl /nologo /std:c++17 /O2 /EHsc /utf-8 /openmp /W4 poisson.cpp /Fe:poisson.exe
set "result=%errorlevel%"
popd
exit /b %result%
