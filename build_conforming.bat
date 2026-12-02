@echo off
rem ---------------------------------------------------------------------------
rem Builds conforming_engine.dll with MSVC (64-bit, OpenMP).
rem 1. Open "x64 Native Tools Command Prompt for VS 20xx" from the Start menu.
rem 2. cd to this folder and run:  build_conforming.bat
rem ---------------------------------------------------------------------------
setlocal
cd /d "%~dp0"
where cl >nul 2>nul
if errorlevel 1 (
    echo ERROR: cl.exe not found. Open "x64 Native Tools Command Prompt for VS" and run this script again.
    exit /b 1
)
if not exist build mkdir build
cl /nologo /O2 /EHsc /MT /LD /std:c++14 /utf-8 /DNOMINMAX /D_CRT_SECURE_NO_WARNINGS ^
   /DVOROPP_VERBOSE=1 /openmp /Fo:build\ /Fe:conforming_engine.dll ^
   conforming_engine.cpp ^
   /Tpvoro\c_loops.cc /Tpvoro\cell.cc /Tpvoro\common.cc /Tpvoro\container.cc ^
   /Tpvoro\container_prd.cc /Tpvoro\pre_container.cc /Tpvoro\unitcell.cc ^
   /Tpvoro\v_base.cc /Tpvoro\v_compute.cc /Tpvoro\wall.cc
if errorlevel 1 (
    echo.
    echo BUILD FAILED. Copy the messages above and send them to me.
    exit /b 1
)
echo.
echo Done: conforming_engine.dll
endlocal
