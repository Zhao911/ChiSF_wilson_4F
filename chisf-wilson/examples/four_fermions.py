import argparse
import math
import os
import subprocess
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description="Run all uuud four-fermion measurements.")
    parser.add_argument("directory", type=Path, help="new directory for inputs and outputs")
    parser.add_argument("--L", type=int, default=4)
    parser.add_argument("--theta", type=float, default=0.5)
    parser.add_argument("--ranks", type=int, default=1)
    parser.add_argument("--single-k", action="store_true", help="only measure direction 1")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    exe = root / "build" / "wilson"
    if not exe.is_file():
        parser.error("run make first")
    sizes = {int(line.split()[0]) for line in (root / "parameters.dat").read_text().splitlines() if line.strip()}
    if args.L != 4 and args.L not in sizes:
        parser.error("use L=4 or a size listed in parameters.dat")
    if args.ranks < 1 or not math.isfinite(args.theta):
        parser.error("expected positive ranks and finite theta")
    directory = args.directory.resolve()
    directory.mkdir(parents=True, exist_ok=False)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    for k in ([1] if args.single_k else [1, 2, 3]):
        for pair in range(1, 17):
            path = directory / f"corr{pair:02d}_k{k}.in"
            settings = dict(gauge_action="wilson", L=args.L, theta=args.theta,
                            m0=0, zf=1, ds=0.5, csw=1, diag_g=1, read_f=int(args.L != 4),
                            comp_par=0, flav1=1, flav2=1, flav3=1, flav4=2,
                            GA=int(k == 1), GB=int(k == 1), GkA=1, GkB=1,
                            corr_type=pair, k_dir=k)
            path.write_text("".join(f"{key} {value}\n" for key, value in settings.items()))
            print(path.name, flush=True)
            subprocess.run(["mpirun", "-np", str(args.ranks), str(exe), str(path),
                            str(path.with_suffix(".out"))], cwd=root, env=env, check=True)


if __name__ == "__main__":
    main()
