#!/bin/sh
# Build the 10G images side by side, each in its own directory under stage3/build (holding its
# lane_model_pkg.sv): sh stage3/synth/run_net_builds.sh img_10x16x16_net:10:16 img_5x32x16_net:5:32
V=${SSA_VIVADO_BIN:-C:/AMDDesignTools/2026.1/Vivado/bin}
export SSA_VETH=${SSA_VETH:-C:/temp/fdfd_board_build/verilog-ethernet}
export SSA_FDFD_ZC706=${SSA_FDFD_ZC706:-C:/dev/FDFD_PE_ZC706/boards/zc706}
here=$(cd "$(dirname "$0")/../build" && pwd)
for spec in "$@"; do
    set -- $(echo $spec | tr ':' ' ')     # dir:lanes:M
    (cd "$here/$1" && "$V/vivado.bat" -mode batch -nojournal -source ../../synth/build_image.tcl -tclargs $2 2 1 $3 > vivado.log 2>&1; echo "$1 exit $?") &
done
wait
