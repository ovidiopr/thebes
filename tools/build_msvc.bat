@echo off
rem Usage: build_msvc.bat <build_dir> [extra cmake args]; put -DNAME=VALUE options in THEBES_CMAKE_ARGS since batch splits at =
rem Uses the newest Visual Studio (2019 or later) with the C++ tools, found by vswhere; THEBES_VCVARS overrides it
setlocal
set SRCDIR=%~dp0..
if not "%THEBES_VCVARS%"=="" goto have_vcvars
set VSWHERE=%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe
if not exist "%VSWHERE%" (
  echo vswhere.exe not found: install Visual Studio 2019 or later, or set THEBES_VCVARS to vcvars64.bat
  exit /b 1
)
for /f "usebackq delims=" %%i in (`"%VSWHERE%" -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath`) do set VSDIR=%%i
if "%VSDIR%"=="" (
  echo No Visual Studio with the C++ tools was found
  exit /b 1
)
set THEBES_VCVARS=%VSDIR%\VC\Auxiliary\Build\vcvars64.bat
:have_vcvars
call "%THEBES_VCVARS%" >nul || exit /b 1
set BDIR=%1
shift
if "%THEBES_GENERATOR%"=="" set THEBES_GENERATOR=NMake Makefiles
cmake -S "%SRCDIR%" -B "%BDIR%" -G "%THEBES_GENERATOR%" -DCMAKE_BUILD_TYPE=Release -DCMAKE_MSVC_DEBUG_INFORMATION_FORMAT=Embedded -DCMAKE_PREFIX_PATH=%THEBES_PREFIX% %THEBES_CMAKE_ARGS% %1 %2 %3 %4 %5 || exit /b 1
cmake --build "%BDIR%" || exit /b 1
