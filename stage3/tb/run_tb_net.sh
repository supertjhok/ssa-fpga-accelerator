#!/bin/sh
# Simulate ssa_net_mbox with xsim (XPM memory from Vivado's precompiled xpm library).
set -e
here=$(cd "$(dirname "$0")" && pwd)
V=${SSA_VIVADO_BIN:-C:/AMDDesignTools/2026.1/Vivado/bin}
mkdir -p "$here/sim_build" && cd "$here/sim_build"
"$V/xvlog.bat" -sv "$here/../rtl/ssa_net_mbox.sv" "$here/tb_net_mbox.sv" > xvlog.log
"$V/xelab.bat" -L xpm -debug off tb_net_mbox -s tb_net > xelab.log
"$V/xsim.bat" tb_net -R | grep -E "ERR|PASS|FAIL"
