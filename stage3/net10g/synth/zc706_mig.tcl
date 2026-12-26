# Generate ZC706 64-bit DDR3-1600 MIG IP (native 512-bit @ 200 MHz ui_clk) from the Xilinx ZC706 mig.prj preset.
proc create_zc706_mig {{preset "C:/AMDDesignTools/2026.1/Vivado/data/xhub/boards/XilinxBoardStore/boards/Xilinx/zc706/1.5/mig.prj"} {debug_en 0}} {
    set fd [open $preset r]
    set input [read $fd]
    close $fd

    set substitutions [list \
        {<PortInterface>AXI</PortInterface>} {<PortInterface>NATIVE</PortInterface>} \
        {<UIExtraClocks>1</UIExtraClocks>} {<UIExtraClocks>0</UIExtraClocks>} \
    ]
    if {$debug_en} {
        lappend substitutions {<Debug_En>OFF</Debug_En>} {<Debug_En>ON</Debug_En>}
    }
    foreach {key replacement} $substitutions {
        if {[string first $key $input] < 0} {
            error "Unexpected ZC706 MIG preset (missing $key): $preset"
        }
    }

    set xml [string map $substitutions $input]
    if {[regsub {<ModuleName>design_1_mig_7series_[01]_0</ModuleName>} $xml {<ModuleName>zc706_mig</ModuleName>} xml] == 0} {
        error "Unexpected ZC706 MIG preset (missing ModuleName tag): $preset"
    }
    set xml [string map [list \
        {<mrCasLatency name="CAS Latency" >6</mrCasLatency>} {<mrCasLatency name="CAS Latency" >11</mrCasLatency>} \
        {<mr2CasWriteLatency name="CAS write latency" >5</mr2CasWriteLatency>} {<mr2CasWriteLatency name="CAS write latency" >8</mr2CasWriteLatency>} \
    ] $xml]
    regsub {<AXIParameters>.*?</AXIParameters>} $xml "" xml

    set cfg [file normalize zc706_mig.prj]
    set fd [open $cfg w]
    puts -nonewline $fd $xml
    close $fd

    create_ip -name mig_7series -vendor xilinx.com -library ip -module_name zc706_mig
    set_property CONFIG.XML_INPUT_FILE $cfg [get_ips zc706_mig]
    set_property GENERATE_SYNTH_CHECKPOINT false [get_files zc706_mig.xci]
    generate_target all [get_ips zc706_mig]
}
