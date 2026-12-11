@echo off
call "C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvars64.bat" >nul
if errorlevel 1 exit /b %errorlevel%
cl /nologo /std:c++20 /O2 /EHsc /Fo"%~dp0long_range_products.obj" /Fe"%~dp0long_range_products.exe" "%~dp0long_range_products.cpp"
if errorlevel 1 exit /b %errorlevel%
cl /nologo /std:c++20 /O2 /EHsc /LD /DPRODUCT_DLL /Fo"%~dp0long_range_products_dll.obj" /Fe"%~dp0long_range_products.dll" "%~dp0long_range_products.cpp" /link /IMPLIB:"%~dp0long_range_products.lib"
