@echo off
rem Build the stage-0 GPU baseline with the VS 2022 Build Tools host compiler (as FDFD_PE does).
call "C:\Program Files (x86)\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat" >nul || exit /b 1
cd /d "%~dp0"
nvcc -O3 -arch=sm_89 -o ssa_dm.exe ssa_dm.cu || exit /b 1
nvcc -O3 -arch=sm_89 -DACC=float -o ssa_dm_f32.exe ssa_dm.cu || exit /b 1
nvcc -O3 -arch=sm_89 -DFIXED -o ssa_dm_fx.exe ssa_dm.cu || exit /b 1
nvcc -O3 -arch=sm_89 -o ssa_ir.exe ssa_ir.cu || exit /b 1
nvcc -O3 -arch=sm_89 -DSSA_IR_WORKER -o ssa_ir_worker.exe ssa_ir.cu || exit /b 1
nvcc -O3 -arch=sm_89 -o ssa_mfk.exe ssa_mfk.cu || exit /b 1
nvcc -O3 -arch=sm_89 -DSSA_IR_ODE -o ssa_ode.exe ssa_ir.cu || exit /b 1
