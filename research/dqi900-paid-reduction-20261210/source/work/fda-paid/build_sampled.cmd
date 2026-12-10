@echo off
call "C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvars64.bat" >nul
if errorlevel 1 exit /b %errorlevel%
cl /nologo /std:c++20 /O2 /EHsc /Fo"%~dp0compile_chart_sampled.obj" /Fe"%~dp0compile_chart_sampled.exe" "%~dp0..\dqi-315072\compile_chart_kmb.cpp"
