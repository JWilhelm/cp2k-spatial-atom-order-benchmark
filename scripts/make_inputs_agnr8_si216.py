"""Benchmark inputs for TOPOLOGY%SPATIAL_ATOM_ORDER: RI-RS G0W0 at the Gamma point for
(1) an isolated armchair graphene nanoribbon (8 dimer lines wide, ~46 A long, H-terminated) and
(2) a Si supercell (3x3x3 conventional cells, 216 atoms, periodic).
Three inputs per system: atoms numbered along the ribbon / cell (ordered), the same atoms in a
random order (random, fixed seed 2026), and random order with SPATIAL_ATOM_ORDER (random_keyword)."""
import numpy as np

D = 1.42  # C-C bond length (A)


def nanoribbon(ncell=11, ndimer=8):
    a1 = np.array([1.5 * D, np.sqrt(3) / 2 * D])
    a2 = np.array([1.5 * D, -np.sqrt(3) / 2 * D])
    pts = []
    for i in range(-60, 60):
        for j in range(-60, 60):
            for b in (np.zeros(2), np.array([D, 0.0])):
                p = i * a1 + j * a2 + b
                if -1e-6 <= p[0] < ncell * 3 * D - 1e-6 and -1e-6 <= p[1] <= (ndimer - 1) * np.sqrt(3) / 2 * D + 1e-6:
                    pts.append(p)
    c = np.array(pts)
    while True:  # remove carbon atoms with only one carbon neighbour
        dist = np.linalg.norm(c[:, None] - c[None], axis=2)
        nn = ((dist > 0.1) & (dist < 1.1 * D)).sum(1)
        if (nn >= 2).all():
            break
        c = c[nn >= 2]
    h = []
    dist = np.linalg.norm(c[:, None] - c[None], axis=2)
    for i in range(len(c)):
        nb = np.where((dist[i] > 0.1) & (dist[i] < 1.1 * D))[0]
        if len(nb) == 2:
            v = 2 * c[i] - c[nb[0]] - c[nb[1]]
            h.append(c[i] + 1.09 * v / np.linalg.norm(v))
    atoms = [("C", p) for p in c] + [("H", p) for p in h]
    atoms.sort(key=lambda a: (round(a[1][0], 3), a[1][1]))  # numbered along the ribbon
    xyz = np.array([[p[0], p[1], 0.0] for _, p in atoms])
    xyz += np.array([5.0, 7.5, 7.5]) - [0, xyz[:, 1].min(), 0]
    box = [xyz[:, 0].max() + 5.0, xyz[:, 1].max() + 7.5, 15.0]
    return [e for e, _ in atoms], xyz, box


def silicon(n=3, a=5.431):
    basis = np.array([[0, 0, 0], [0, .5, .5], [.5, 0, .5], [.5, .5, 0]])
    basis = np.vstack([basis, basis + .25])
    xyz = [(np.array([i, j, k]) + b) * a for i in range(n) for j in range(n) for k in range(n) for b in basis]
    return ["Si"] * len(xyz), np.array(xyz), [n * a] * 3


KINDS = {"C": ("DZVP-MOLOPT-SR-GTH", "RI_22_3_3_2_0_0_0_0_7.7e-03", "GTH-PBE-q4"),
         "H": ("DZVP-MOLOPT-SR-GTH", "RI_11_2_3_0_0_0_0_0_3.5e-03", "GTH-PBE-q1"),
         "Si": ("DZVP-MOLOPT-SR-GTH", "RI_26_3_2_2_1_0_0_0_1.6e-03", "GTH-PBE-q4")}


def write(name, elements, xyz, box, keyword):
    kinds = "".join(f"""    &KIND {e}
      BASIS_SET {KINDS[e][0]}
      BASIS_SET RI_AUX {KINDS[e][1]}
      POTENTIAL {KINDS[e][2]}
    &END KIND
""" for e in sorted(set(elements)))
    coord = "\n".join(f"      {e:2s} {x:14.8f} {y:14.8f} {z:14.8f}" for e, (x, y, z) in zip(elements, xyz))
    topo = "    &TOPOLOGY\n      SPATIAL_ATOM_ORDER\n    &END TOPOLOGY\n" if keyword else ""
    open(f"{name}.inp", "w").write(f"""&GLOBAL
  PROJECT {name}
  PRINT_LEVEL MEDIUM
  RUN_TYPE ENERGY
&END GLOBAL
&FORCE_EVAL
  METHOD Quickstep
  &DFT
    BASIS_SET_FILE_NAME BASIS_MOLOPT
    BASIS_SET_FILE_NAME BASIS_RI_MOLOPT
    POTENTIAL_FILE_NAME GTH_POTENTIALS
    SORT_BASIS EXP
    &MGRID
      CUTOFF 400
      REL_CUTOFF 50
    &END MGRID
    &QS
      EPS_DEFAULT 1.0E-12
      EPS_PGF_ORB 1.0E-12
    &END QS
    &SCF
      ADDED_MOS -1
      EPS_EIGVAL 1.0E-12
      EPS_SCF 1.0E-7
      MAX_SCF 500
      SCF_GUESS ATOMIC
      &DIAGONALIZATION ON
        ALGORITHM STANDARD
      &END DIAGONALIZATION
      &MIXING
        METHOD BROYDEN_MIXING
        ALPHA 0.2
        BETA 0.5
        NBROYDEN 8
      &END MIXING
    &END SCF
    &XC
      &XC_FUNCTIONAL PBE
      &END XC_FUNCTIONAL
    &END XC
  &END DFT
  &PROPERTIES
    &BANDSTRUCTURE
      &GW
        NUM_TIME_FREQ_POINTS 10
        &RI_RS
        &END RI_RS
      &END GW
    &END BANDSTRUCTURE
  &END PROPERTIES
  &SUBSYS
    &CELL
      ABC {box[0]:.4f} {box[1]:.4f} {box[2]:.4f}
      PERIODIC XYZ
    &END CELL
    &COORD
{coord}
    &END COORD
{kinds}{topo}  &END SUBSYS
&END FORCE_EVAL
""")


rng = np.random.default_rng(2026)
for system, (elements, xyz, box) in {"agnr8": nanoribbon(), "si216": silicon()}.items():
    perm = rng.permutation(len(elements))
    write(f"{system}_ordered", elements, xyz, box, False)
    write(f"{system}_random", [elements[i] for i in perm], xyz[perm], box, False)
    write(f"{system}_random_keyword", [elements[i] for i in perm], xyz[perm], box, True)
    ne = {e: elements.count(e) for e in set(elements)}
    print(system, len(elements), ne, "box", np.round(box, 2))
