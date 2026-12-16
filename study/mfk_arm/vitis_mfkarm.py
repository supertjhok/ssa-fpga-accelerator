"""Build the mfkarm app (study/mfk_arm/mfk.c + the current mfk_model.h) for core 0 (run: vitis -s vitis_mfkarm.py).

Uses the PS-only platform of stage3/arm/mk_ssarun.py (same workspace, $SSA_ARM_WORK/ws), so run that
once first. Builds at -O2 with -DMFK_ARM; the template's -O0 default is replaced.
"""
import os
import re
import shutil
import vitis

WORK = os.environ.get("SSA_ARM_WORK", "C:/temp/ssa_arm").replace("\\", "/")
WS = WORK + "/ws"
HERE = os.path.dirname(os.path.abspath(__file__))
client = vitis.create_client()
try:
    client.set_workspace(path=WS)
    xpfm = os.path.join(WS, "zc706_ps/export/zc706_ps/zc706_ps.xpfm")
    try:
        app = client.get_component(name="mfkarm")
    except Exception:
        app = client.create_app_component(name="mfkarm", platform=xpfm, domain="a9_0", template="empty_application")
    for f in ("mfk.c", "mfk_model.h"):
        shutil.copy(os.path.join(HERE, f), os.path.join(WS, "mfkarm", "src", f))
    uc = os.path.join(WS, "mfkarm", "src", "UserConfig.cmake")
    t = open(uc).read()
    t = re.sub(r"set\(USER_COMPILE_OPTIMIZATION_LEVEL -O\w\)", "set(USER_COMPILE_OPTIMIZATION_LEVEL -O2)", t)
    t = re.sub(r"set\(USER_COMPILE_DEFINITIONS\s*(\"\"\s*)?\)", "set(USER_COMPILE_DEFINITIONS\n\"MFK_ARM\"\n)", t)
    t = re.sub(r"set\(USER_LINK_LIBRARIES\s*\)", "set(USER_LINK_LIBRARIES\nm\n)", t)
    assert "\"MFK_ARM\"" in t and "USER_LINK_LIBRARIES\nm" in t, "UserConfig.cmake not patched"
    open(uc, "w").write(t)
    app.build()
    print("ELF", os.path.join(WS, "mfkarm", "build", "mfkarm.elf"))
finally:
    vitis.dispose()   # a failed build must not leave the server holding the workspace
