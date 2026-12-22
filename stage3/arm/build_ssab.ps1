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
    [string]$Workspace = "C:/temp/ssa_arm/ws",
    [string]$Gcc = "C:/AMDDesignTools/2026.1/gnu/aarch32/nt/gcc-arm-none-eabi/bin/arm-none-eabi-gcc.exe"
)
$ErrorActionPreference = "Stop"
$bsp = "$Workspace/zc706_ps/export/zc706_ps/sw/a9_0"
$app = "$Workspace/ssarun/src"
Push-Location "$PSScriptRoot/../.."
try {
    $dest = "stage3/build/img_w7_1x4096_repair_net"
    $version = 7
    $defs = @("-DSSA_W7")
    if ($Pipe -or $Flow -or $Wide) {
        if ($Five -or $Array -or $Paged -or $Proposals -or $Autonomous -or $Direct -or $Mig -or
            ($Pipe -and $Flow) -or ($Wide -and ($Pipe -or $Flow))) { throw "Use -Pipe, -Flow or -Wide alone" }
        $dest = "stage3/build/img_w7_ddr_pipe_net"
        $version = 16
        $defs += @("-DSSA_W7_DDR", "-DSSA_W7_PROPOSALS", "-DSSA_W7_DDR_AUTO", "-DSSA_W7_DDR_HP", "-DSSA_W7_MIG", "-DSSA_W7_PIPE")
        if ($Flow -or $Wide) {
            $dest = "stage3/build/img_w7_ddr_flow_net"
            $version = 17
            $defs += "-DSSA_W7_FLOW"
        }
        if ($Wide) {
            $dest = "stage3/build/img_w7_ddr_wide_net"
            $version = 18
            $defs += "-DSSA_W7_WIDE"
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
