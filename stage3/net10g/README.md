# 10G network and memory files for the ZC706

Used by [build_image.tcl](../synth/build_image.tcl). Unchanged copies from the author's FDFD_PE project (folder
`boards/zc706`, branch `zc706`, commit a423ea8), so that the images can be built from this repository.

| File | Purpose | Licence |
|---|---|---|
| `rtl/zc706_10g_phy_wrapper.sv` | transceiver, clocks and resets of the SFP+ port P2 | MIT, as this repository |
| `rtl/zc706_10g_gearbox_shim.sv` | adapts the transceiver's data rate to verilog-ethernet | MIT, as this repository |
| `rtl/zc706_ddr_recal.sv` | restarts the memory controller so that it calibrates again | MIT, as this repository |
| `rtl/zc706_si5324_init.v`, `rtl/i2c_master.v` | start-up of the clock chip | MIT, Alex Forencich (notice in each file) |
| `synth/zc706_gtx_10g.tcl` | makes the transceiver core with Vivado's wizard | MIT, as this repository |
| `synth/zc706_mig.tcl` | makes the memory controller from the board settings that come with Vivado | MIT, as this repository |

The generated AMD cores are not included. Vivado makes them during the build.
