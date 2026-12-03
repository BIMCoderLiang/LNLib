@echo off
rem ---------------------------------------------------------------------------
rem  build.bat            configure and open the native C++ solution (default)
rem  build.bat api        configure and build every target, including the
rem                       optional C API / .NET / Python binding layers
rem ---------------------------------------------------------------------------
setlocal
set oldPath=%cd%
cd /d %~dp0

if /I "%~1"=="api" goto build_api

cmake -S . -B build
cmake --open build
goto done

:build_api
rem The binding layers are OFF by default, which is why they were able to stop
rem compiling without anyone noticing. Use this mode (and CI) to keep them
rem buildable: it enables ENABLE_DOTNET_API and ENABLE_PYTHON_API and builds.
cmake -S . -B build -DENABLE_DOTNET_API=ON -DENABLE_PYTHON_API=ON
if errorlevel 1 goto failed
cmake --build build --config Release
if errorlevel 1 goto failed
echo.
echo Build succeeded. Output: build\Release
goto done

:failed
echo.
echo Build FAILED.
cd /d %oldPath%
endlocal
exit /b 1

:done
cd /d %oldPath%
endlocal
