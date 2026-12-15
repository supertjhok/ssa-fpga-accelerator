# (copied from FDFD_PE boards/zc706/synth/program_zc706.tcl)
# Program the connected Xilinx ZC706 (xc7z045*) over JTAG without touching other boards.
set argc [llength $argv]
if {$argc == 3} {
    lassign $argv bit_path hardware_port chip_port
    if {![file isfile $bit_path]} { error "Selected bitstream does not exist: $bit_path" }
    open_hw_manager
    connect_hw_server -url 127.0.0.1:$hardware_port -cs_url 127.0.0.1:$chip_port -allow_non_jtag
} elseif {$argc <= 1} {
    set bit_path [lindex $argv 0]
    if {$bit_path eq ""} {
        set bit_path [file normalize [file join [file dirname [info script]] reports zc706_10g_echo.bit]]
    }
    if {![file isfile $bit_path]} { error "Selected bitstream does not exist: $bit_path" }
    open_hw_manager
    connect_hw_server -allow_non_jtag
} else {
    error "Expected optional bitstream path, or <bitstream> <hardware_port> <chip_port>"
}

set found 0
foreach t [get_hw_targets -quiet] {
    open_hw_target $t
    set devs [get_hw_devices -quiet xc7z045*]
    if {[llength $devs] > 0} {
        set dev [lindex $devs 0]
        current_hw_device $dev
        set_property PROGRAM.FILE $bit_path $dev
        program_hw_devices $dev
        refresh_hw_device $dev
        puts "PROGRAMMED_ZC706=$dev ($t)"
        puts "SSA_ZC706_PROGRAMMED"
        close_hw_target
        set found 1
        break
    }
    close_hw_target
}
disconnect_hw_server
close_hw_manager
if {!$found} { error "No xc7z045* JTAG target found. Connect ZC706 USB-JTAG (J21/U27) and power it on." }
