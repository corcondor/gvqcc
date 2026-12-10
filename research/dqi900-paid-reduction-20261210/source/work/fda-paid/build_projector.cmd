@echo off
call "C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvars64.bat" >nul
if errorlevel 1 exit /b %errorlevel%
cl /nologo /std:c++20 /O2 /EHsc /LD /Fo"%~dp0project_mask.obj" /Fe"%~dp0project_mask.dll" "%~dp0project_mask.cpp"
