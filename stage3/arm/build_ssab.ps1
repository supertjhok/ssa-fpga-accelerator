# Reuse the ssarun BSP and linker script. Keep both release ELFs intact.
param(
    [switch]$Array,
    [ValidateSet("private", "shared", "auto")][string]$Five,
    [switch]$Paged,
    [switch]$Proposals,
    [switch]$Autonomous,
    [switch]$Direct,
    [switch]$Mig,
    [switch]$Pipe,
    [switch]$Flow,
    [switch]$Wide,
    [switch]$Prefetch,
    [switch]$Pair,
    [switch]$Quad,
    [switch]$Burst,
    [switch]$II2,
    [switch]$Window,
    [switch]$Rapid,
    [switch]$Restore,
    [switch]$Offset,
    [switch]$Resident,
    [switch]$Compiled,
    [switch]$Groups,
    [switch]$Envelope,
    [switch]$Thin,
    [switch]$Incremental,
    [switch]$Volume,
    [switch]$Parallel,
    [switch]$Overlap,
    [switch]$Sparse,
    [switch]$Ext,
    [switch]$Guard,
    [switch]$Compact,
    [string]$Workspace = "C:/temp/ssa_arm/ws",
    [string]$Gcc = "C:/AMDDesignTools/2026.1/gnu/aarch32/nt/gcc-arm-none-eabi/bin/arm-none-eabi-gcc.exe"
)
if ($Rapid) { $Restore = [switch]$true }
if ($Restore) { $Offset = [switch]$true }
if ($Offset) { $Resident = [switch]$true }
if ($Resident) { $Compiled = [switch]$true }
if ($Compiled) { $Groups = [switch]$true }
if ($Groups) { $Envelope = [switch]$true }
if ($Envelope) { $Thin = [switch]$true }
if ($Thin) { $Incremental = [switch]$true }
if ($Incremental) { $Volume = [switch]$true }
if ($Volume) { $Parallel = [switch]$true }
if ($Parallel) { $Overlap = [switch]$true }
if ($Overlap) { $Sparse = [switch]$true }
if ($Sparse) { $Ext = [switch]$true }
if ($Ext) { $Guard = [switch]$true }
$ErrorActionPreference = "Stop"
$bsp = "$Workspace/zc706_ps/export/zc706_ps/sw/a9_0"
$app = "$Workspace/ssarun/src"
Push-Location "$PSScriptRoot/../.."
try {
    $dest = "stage3/build/img_w7_1x4096_repair_net"
    $version = 7
    $defs = @("-DSSA_W7")
    if ($Pipe -or $Flow -or $Wide -or $Prefetch -or $Pair -or $Quad -or $Burst -or $II2 -or $Window -or $Compact -or $Guard) {
        if ($Five -or $Array -or $Paged -or $Proposals -or $Autonomous -or $Direct -or $Mig -or
            (@($Pipe, $Flow, $Wide, $Prefetch, $Pair, $Quad, $Burst, $II2, $Window, $Compact, $Guard).Where({ $_.IsPresent }).Count -gt 1)) { throw "Use -Pipe, -Flow, -Wide, -Prefetch, -Pair, -Quad, -Burst, -II2, -Window, -Compact or -Guard alone" }
        $dest = "stage3/build/img_w7_ddr_pipe_net"
        $version = 16
        $defs += @("-DSSA_W7_DDR", "-DSSA_W7_PROPOSALS", "-DSSA_W7_DDR_AUTO", "-DSSA_W7_DDR_HP", "-DSSA_W7_MIG", "-DSSA_W7_PIPE")
        if ($Flow -or $Wide -or $Prefetch -or $Pair -or $Quad -or $Burst -or $II2 -or $Window -or $Compact -or $Guard) {
            $dest = "stage3/build/img_w7_ddr_flow_net"
            $version = 17
            $defs += "-DSSA_W7_FLOW"
        }
        if ($Wide -or $Prefetch -or $Pair -or $Quad -or $Burst -or $II2 -or $Window -or $Compact -or $Guard) {
            $dest = "stage3/build/img_w7_ddr_wide_net"
            $version = 18
            $defs += "-DSSA_W7_WIDE"
        }
        if ($Prefetch -or $Pair -or $Quad -or $Burst -or $II2 -or $Window -or $Compact -or $Guard) {
            $dest = "stage3/build/img_w7_ddr_prefetch_net"
            $version = 19
            $defs += "-DSSA_W7_PREFETCH"
        }
        if ($Pair -or $Quad -or $Burst -or $II2 -or $Window -or $Compact -or $Guard) {
            $dest = "stage3/build/img_w7_ddr_pair_net"
            $version = 20
            $defs += "-DSSA_W7_PAIR"
        }
        if ($Quad -or $Burst -or $II2 -or $Window -or $Compact -or $Guard) {
            $dest = "stage3/build/img_w7_ddr_quad_net"
            $version = 21
            $defs += "-DSSA_W7_QUAD"
        }
        if ($Burst -or $II2 -or $Window -or $Compact -or $Guard) {
            $dest = "stage3/build/img_w7_ddr_burst_net"
            $version = 22
            $defs += "-DSSA_W7_BURST"
        }
        if ($II2 -or $Window -or $Compact -or $Guard) {
            $dest = "stage3/build/img_w7_ddr_ii2_net"
            $version = 23
            $defs += "-DSSA_W7_II2"
        }
        if ($Window -or $Compact -or $Guard) {
            $dest = "stage3/build/img_w7_ddr_window_net"
            $version = 24
            $defs += "-DSSA_W7_WINDOW"
        }
        if ($Compact -or $Guard) {
            $dest = "stage3/build/img_w7_ddr_compact_net"
            $version = 25
            $defs += "-DSSA_W7_COMPACT"
        }
        if ($Guard) {
            $dest = "stage3/build/img_w7_ddr_guard_net"
            $version = 26
            $defs += "-DSSA_W7_GUARD"
            if ($Ext) {
                $dest = "stage3/build/img_w7_ddr_ext_net"
                $version = 27
                $defs += "-DSSA_W7_EXT"
                if ($Sparse) {
                    $dest = "stage3/build/img_w7_ddr_sparse_net"
                    $version = 28
                    $defs += "-DSSA_W7_SPARSE"
                    if ($Overlap) {
                        $dest = "stage3/build/img_w7_ddr_overlap_net"
                        $version = 29
                        $defs += "-DSSA_W7_OVERLAP"
                        if ($Parallel) {
                            $dest = "stage3/build/img_w7_ddr_parallel_net"
                            $version = 30
                            $defs += "-DSSA_W7_PARALLEL"
                        }
                    }
                }
            }
        }
    } elseif ($Mig) {
        if ($Five -or $Array -or $Paged -or $Proposals -or $Autonomous -or $Direct) { throw "Use -Mig alone" }
        $dest = "stage3/build/img_w7_ddr_mig_net"
        $version = 15
        $defs += @("-DSSA_W7_DDR", "-DSSA_W7_PROPOSALS", "-DSSA_W7_DDR_AUTO", "-DSSA_W7_DDR_HP", "-DSSA_W7_MIG")
    } elseif ($Direct) {
        if ($Five -or $Array -or $Paged -or $Proposals -or $Autonomous) { throw "Use -Direct alone" }
        $dest = "stage3/build/img_w7_ddr_hp_net"
        $version = 14
        $defs += @("-DSSA_W7_DDR", "-DSSA_W7_PROPOSALS", "-DSSA_W7_DDR_AUTO", "-DSSA_W7_DDR_HP")
    } elseif ($Autonomous) {
        if ($Five -or $Array -or $Paged -or $Proposals) { throw "Use -Autonomous alone" }
        $dest = "stage3/build/img_w7_ddr_auto_net"
        $version = 13
        $defs += @("-DSSA_W7_DDR", "-DSSA_W7_PROPOSALS", "-DSSA_W7_DDR_AUTO")
    } elseif ($Proposals) {
        if ($Five -or $Array -or $Paged) { throw "Use -Proposals alone" }
        $dest = "stage3/build/img_w7_ddr_pl_net"
        $version = 12
        $defs += @("-DSSA_W7_DDR", "-DSSA_W7_PROPOSALS")
    } elseif ($Paged) {
        if ($Five -or $Array) { throw "Use -Paged alone" }
        $dest = "stage3/build/img_w7_ddr_net"
        $version = 11
        $defs += "-DSSA_W7_DDR"
    } elseif ($Five) {
        if ($Array) { throw "Use -Five or -Array, not both" }
        $dest = "stage3/build/img_w7_5x4096_net"
        $version = 9
        $defs += @("-DSSA_W7_ARRAY", "-DSSA_W7_FIVE")
        if ($Five -eq "auto") {
            $defs += "-DSSA_W7_AUTO"
            $dest = "stage3/build/img_w7_5x4096_auto_net"
            $version = 10
        } elseif ($Five -eq "shared") {
            $defs += "-DSSA_W7_SHARED"
            $dest = "stage3/build/img_w7_5x4096_shared_net"
        }
    } elseif ($Array) {
        $dest = "stage3/build/img_w7_4x4096_net"
        $version = 8
        $defs += "-DSSA_W7_ARRAY"
    }
    if ($Volume) {
        $dest = "stage3/build/img_w7_ddr_volume_net"
        $version = 31
        $defs += "-DSSA_W7_VOLUME"
        if ($Incremental) {
            $dest = "stage3/build/img_w7_ddr_incremental_net"
            $version = 32
            $defs += "-DSSA_W7_INCREMENTAL"
        }
        if ($Thin) {
            $dest = "stage3/build/img_w7_ddr_thin_net"
            $version = 33
            $defs += "-DSSA_W7_THIN"
            if ($Envelope) {
                $dest = "stage3/build/img_w7_ddr_envelope_net"
                $version = 34
                $defs += "-DSSA_W7_ENVELOPE"
                if ($Groups) {
                    $dest = "stage3/build/img_w7_ddr_groups_net"
                    $version = 35
                    $defs += "-DSSA_W7_GROUPS"
                    if ($Compiled) {
                        $dest = "stage3/build/img_w7_ddr_compiled_net"
                        $version = 36
                        $defs += "-DSSA_W7_COMPILED"
                        if ($Resident) {
                            $dest = "stage3/build/img_w7_ddr_resident_net"
                            $version = 37
                            $defs += "-DSSA_W7_RESIDENT"
                            if ($Offset) {
                                $dest = "stage3/build/img_w7_ddr_offset_net"
                                $version = 38
                                $defs += "-DSSA_W7_OFFSET"
                                if ($Restore) {
                                    $dest = "stage3/build/img_w7_ddr_restore_net"
                                    $version = 39
                                    $defs += "-DSSA_W7_RESTORE"
                                    if ($Rapid) {
                                        $dest = "stage3/build/img_w7_ddr_rapid_net"
                                        $version = 40
                                        $defs += "-DSSA_W7_RAPID"
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    if (($Volume -and !$Thin) -or ($Envelope -and !$Offset)) {
        $baseImage = if ($Envelope) { "W7_DDR_THIN" } else { "W7_DDR_PARALLEL" }
        python -c "from ssafpga import images; images.verify(images.store()/images.$baseImage)"
        if ($LASTEXITCODE -ne 0) { throw "Missing verified $baseImage archive" }
        $src = python -c "from ssafpga import images; print(images.store()/images.$baseImage)"
        New-Item -ItemType Directory -Force $dest | Out-Null
        foreach ($file in 'ssa_zc706.bit','ssa_zc706_ps7_init.tcl','image_id.txt') {
            Copy-Item -LiteralPath (Join-Path $src $file) -Destination $dest
        }
    }
    New-Item -ItemType Directory -Force $dest | Out-Null
    & $Gcc -Iinclude "-I$bsp/include" -DSDT -mcpu=cortex-a9 -mfpu=vfpv3 -mfloat-abi=hard `
        "-specs=$bsp/Xilinx.spec" -O2 -Wall -Wextra @defs stage3/arm/ssajob.c `
        "-Wl,-T,$app/lscript.ld" "-L$app" "-L$bsp/lib" `
        "-Wl,--start-group,-lxilstandalone,-lxiltimer,-lxil,-lgcc,-lc,-lm,--end-group" -o "$dest/ssajob.elf"
    if ($LASTEXITCODE -ne 0) { throw "W7 ARM build failed" }
    Set-Content -Path "$dest/ssajob.version" -Value $version -Encoding ascii
} finally {
    Pop-Location
}
