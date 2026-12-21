"""Create/update the Vitis workspace for the ARM programs (run with: vitis -s mk_ssarun.py).

PS-only platform (ZC706 preset, ARM 800 MHz) from zc706_ps.xsa: the BSP does not depend on the PL,
so the same platform serves every PL image (FDFD_PE does the same). The PL clock comes from the
image's own ps7_init.tcl at run time. Workspace C:/temp/ssa_arm/ws:
  ssarun   core 0, domain a9_0: the bus-program runner (ssarun.c)
  ssajob   core 0, domain a9_0: the job server of the 10G images (ssajob.c)
  pwrmon1  core 1, domain a9_1 (USE_AMP=1: no SCU/L2 setup), linked at 0x01000000 (14 MiB, clear of
           ssarun's code at 0x00100000 and its data from 0x01F00000): the power monitor (pwrmon1.c)
Core 0 must start first: its boot code invalidates the SCU tags. Both apps build at -O2.
"""
import os
import re
import shutil
import vitis

WORK = os.environ.get("SSA_ARM_WORK", "C:/temp/ssa_arm").replace("\\", "/")
WS = WORK + "/ws"
HERE = os.path.dirname(os.path.abspath(__file__))
client = vitis.create_client()
client.set_workspace(path=WS)
xpfm = os.path.join(WS, "zc706_ps/export/zc706_ps/zc706_ps.xpfm")
if not os.path.exists(xpfm):
    plat = client.create_platform_component(name="zc706_ps", hw_design=WORK + "/zc706_ps.xsa",
                                            os="standalone", cpu="ps7_cortexa9_0", domain_name="a9_0")
    plat.build()
plat = client.get_component(name="zc706_ps")
if not os.path.isdir(os.path.join(WS, "zc706_ps/export/zc706_ps/sw/a9_1")):
    d1 = plat.add_domain(cpu="ps7_cortexa9_1", os="standalone", name="a9_1")
    d1.set_config(option="proc", param="proc_extra_compiler_flags", value="-g -Wall -Wextra -DUSE_AMP=1")
    plat.build()

for name, dom, src in (("ssarun", "a9_0", "ssarun.c"), ("pwrmon1", "a9_1", "pwrmon1.c"), ("ssajob", "a9_0", "ssajob.c")):
    try:
        app = client.get_component(name=name)
    except Exception:
        app = client.create_app_component(name=name, platform=xpfm, domain=dom, template="empty_application")
    shutil.copy(os.path.join(HERE, src), os.path.join(WS, name, "src", src))
    uc = os.path.join(WS, name, "src", "UserConfig.cmake")      # -O2 (the template's default is -O0)
    t = open(uc).read()
    t = re.sub(r"set\(USER_COMPILE_OPTIMIZATION_LEVEL -O\w\)", "set(USER_COMPILE_OPTIMIZATION_LEVEL -O2)", t)
    if name == "ssajob":                  # timeline actions (include/ssa_w5.h) need libm
        shutil.copy(os.path.join(HERE, "..", "..", "include", "ssa_w5.h"), os.path.join(WS, name, "src", "ssa_w5.h"))
        t = re.sub(r"set\(USER_LINK_LIBRARIES\n\)", "set(USER_LINK_LIBRARIES\nm\n)", t)
    open(uc, "w").write(t)
    if name == "pwrmon1":
        ld = os.path.join(WS, name, "src", "lscript.ld")
        s = open(ld).read()
        s = re.sub(r"(ps7_ddr_0_memory_0 : ORIGIN = )0x[0-9a-fA-F]+, LENGTH = 0x[0-9a-fA-F]+",
                   r"\g<1>0x1000000, LENGTH = 0xE00000", s)
        open(ld, "w").write(s)
    app.build()
    if name == "ssajob":
        # Allow planning a cold start without first programming the board.
        with open(os.path.join(WS, name, "src", src)) as f:
            version = re.search(r"^#define\s+VERSION\s+(\d+)u", f.read(), re.MULTILINE).group(1)
        with open(os.path.join(WS, name, "build", "ssajob.version"), "w") as f:
            f.write(version + "\n")
    print("ELF", os.path.join(WS, name, "build", name + ".elf"))
vitis.dispose()
