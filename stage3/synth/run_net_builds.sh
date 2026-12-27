#!/bin/sh
# Build the 10G images side by side, each in its own directory under stage3/build (holding its
# lane_model_pkg.sv): sh stage3/synth/run_net_builds.sh img_10x16x16_net:10:16 img_5x32x16_net:5:32
V=${SSA_VIVADO_BIN:-C:/AMDDesignTools/2026.1/Vivado/bin}
export SSA_VETH=${SSA_VETH:-C:/temp/fdfd_board_build/verilog-ethernet}
here=$(cd "$(dirname "$0")/../build" && pwd)
# A fourth field gives rate tables per lane (docs/rational_lane.md): img_8x16x16_rt6_net:8:16:6
for spec in "$@"; do
    set -- $(echo $spec | tr ':' ' ')     # dir:lanes:M[:tables]
    (cd "$here/$1" && "$V/vivado.bat" -mode batch -nojournal -source ../../synth/build_image.tcl -tclargs $2 2 1 $3 0 0 0 0 ${4:-0} > vivado.log 2>&1; echo "$1 exit $?") &
done
wait
