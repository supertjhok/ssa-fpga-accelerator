# Netlist check, sourced after synth_design: every diffusion sampler (dsampler, stage2/rtl/diffuse_unit.sv)
# must keep its per-job tables. Vivado 2026.1 once removed them all by constant propagation (an
# asynchronous lmap/smap read fed straight into a delay line; see the comment at pre_t in the RTL): the
# image met timing and XSIM was bit-exact, but on the board no job ever drew. Designs without a
# diffusion unit pass (no samplers).
set bad 0
set kinds [dict create]
# memories only: retiming moves plain logic out of the hierarchy (stray g_s[k].u_s/ prefixes at the top)
foreach c [get_cells -quiet -hier -filter {NAME =~ *u_s/* && IS_PRIMITIVE && REF_NAME =~ RAM*}] {
    set i [string first "u_s/" $c]
    set p [string range $c 0 [expr {$i + 3}]]
    if {![string match {*g_s\[*\].u_s/} $p]} continue
    set leaf [string range $c [expr {$i + 4}] end]
    foreach k {xr_reg nbt_reg lmap_reg smap_reg rmem_reg} {
        if {[string match "${k}*" $leaf]} { dict set kinds $p $k 1 }
    }
    if {![dict exists $kinds $p]} { dict set kinds $p seen 1 }
}
foreach p [dict keys $kinds] {
    foreach k {xr_reg nbt_reg lmap_reg smap_reg rmem_reg} {
        if {![dict exists $kinds $p $k]} { puts "SAMPLER_LOST $p$k"; incr bad }
    }
}
puts "SAMPLER_CHECK samplers=[dict size $kinds] bad=$bad"
if {$bad > 0} { error "SAMPLER_CHECK: $bad sampler table(s) removed by synthesis" }
