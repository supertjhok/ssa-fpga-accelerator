"""Exercise resident hits, DDR residuals and incremental two-level repairs."""
from sim import HERE, run, tool

if __name__ == "__main__":
    build = HERE / "build/w7_paged_sim"
    build.mkdir(parents=True, exist_ok=True)
    run([tool("xvlog"), "-sv", str(HERE/"rtl/lane_b_select.sv"),
         str(HERE/"rtl/lane_b_paged.sv"), str(HERE/"tb/tb_lane_b_paged.sv")], build)
    run([tool("xelab"), "-O3", "tb_lane_b_paged", "-s", "paged"], build)
    out = run([tool("xsim"), "paged", "--runall"], build)
    if "PASS paged selector" not in out:
        raise SystemExit(out[-2000:])
    print(next(line for line in out.splitlines() if "PASS paged selector" in line))
