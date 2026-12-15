"""Variants of the RI-RS G0W0 runs of Tyagi, Graml, Wilhelm (github RitajTyagi/Low_Scaling_RI-RS_G0W0_CP2K,
nanographene L = 16, 32, 64) and of Ritaj's Si293H172 cluster: atoms in the order of the original file,
in a random order (seed 2026), and in the random order with &TOPOLOGY SPATIAL_ATOM_ORDER T.
All variants start from SCF_GUESS ATOMIC (a restart file has the atoms in the original order).
Prints the mean distance of atoms with consecutive numbers (original, random, Morton order of the cube)."""
import os, re, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def read_xyz(path):
    lines = open(path).read().splitlines()
    n = int(lines[0].split()[0])
    rows = [l.split() for l in lines[2:2 + n]]
    return [r[0] for r in rows], np.array([[float(x) for x in r[1:4]] for r in rows])


def write_xyz(path, sym, pos, comment):
    with open(path, "w") as f:
        f.write(f"{len(sym)}\n{comment}\n")
        for s, p in zip(sym, pos):
            f.write(f"{s:3s} {p[0]:16.10f} {p[1]:16.10f} {p[2]:16.10f}\n")


def mean_consecutive(pos):
    return np.linalg.norm(np.diff(pos, axis=0), axis=1).mean()


def morton_order(pos):
    lo = pos.min(axis=0)
    span = (pos.max(axis=0) - lo).max()
    q = np.clip(((pos - lo) / span * (2**21 - 1)).astype(np.int64), 0, 2**21 - 1)

    def split3(a):
        a = a & 0x1FFFFF
        a = (a | a << 32) & 0x1F00000000FFFF
        a = (a | a << 16) & 0x1F0000FF0000FF
        a = (a | a << 8) & 0x100F00F00F00F00F
        a = (a | a << 4) & 0x10C30C30C30C30C3
        a = (a | a << 2) & 0x1249249249249249
        return a

    code = split3(q[:, 0]) | split3(q[:, 1]) << 1 | split3(q[:, 2]) << 2
    return np.argsort(code, kind="stable")


for name in sys.argv[1:]:
    d = os.path.join(HERE, name)
    sym, pos = read_xyz(os.path.join(d, "struc.xyz"))
    perm = np.random.default_rng(2026).permutation(len(sym))
    write_xyz(os.path.join(d, "struc_random.xyz"), [sym[i] for i in perm], pos[perm],
              "atoms of struc.xyz in random order (numpy default_rng(2026).permutation)")
    inp = open(os.path.join(d, "input.inp")).read()
    inp = re.sub(r"SCF_GUESS\s+RESTART", "SCF_GUESS ATOMIC", inp)
    assert "SCF_GUESS ATOMIC" in inp
    open(os.path.join(d, f"{name}_original.inp"), "w").write(inp)
    rnd = inp.replace("COORD_FILE_NAME struc.xyz", "COORD_FILE_NAME struc_random.xyz")
    assert rnd != inp
    open(os.path.join(d, f"{name}_random.inp"), "w").write(rnd)
    key = re.sub(r"(COORD_FILE_NAME struc_random.xyz)", r"\1\n  SPATIAL_ATOM_ORDER T", rnd)
    open(os.path.join(d, f"{name}_random_keyword.inp"), "w").write(key)
    m = morton_order(pos[perm])
    print(f"{name}: {len(sym)} atoms, extent {np.ptp(pos, axis=0).round(1)} A, mean distance of consecutive "
          f"atoms original {mean_consecutive(pos):.2f}, random {mean_consecutive(pos[perm]):.2f}, "
          f"Morton {mean_consecutive(pos[perm][m]):.2f} A")
