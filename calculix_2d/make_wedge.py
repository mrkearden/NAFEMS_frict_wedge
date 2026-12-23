"""NAFEMS sliding wedge, CalculiX, 2D plane strain (N, m).
Assumed geometry (not in slides): contactor 10 long, left side 3, right side 2,
sliding on a 1:10 slope; thickness 1."""
E, nu, G, F, t = 206e9, 0.3, 3058.0, 1500.0, 1.0
L, slope = 10.0, 0.1
CASES = {"mu00": (0.0, 1194.0), "mu01": (0.1, 882.0), "mu02": (0.2, 563.9)}

def block(x0, x1, ybot, ytop, nx, ny, n0, e0):
    nodes, elems = [], []
    nid = lambda i, j: n0 + j*(nx+1) + i
    for j in range(ny+1):
        for i in range(nx+1):
            x = x0 + (x1-x0)*i/nx
            y = ybot(x) + (ytop(x)-ybot(x))*j/ny
            nodes.append((nid(i, j), x, y))
    for j in range(ny):
        for i in range(nx):
            elems.append((e0+j*nx+i, nid(i,j), nid(i+1,j), nid(i+1,j+1), nid(i,j+1)))
    return nodes, elems

surf = lambda x: slope*x
# contactor spans x = 0..10, target x = -3..15
cn, ce = block(0, L, surf, lambda x: 3.0, 20, 6, 1, 1)
tn, te = block(-3, 15, lambda x: -1.5, surf, 27, 2, 1001, 1001)
area = 3*L - slope*L*L/2
left = [1 + j*21 for j in range(7)]
weight = [1/12] + [1/6]*5 + [1/12]      # tributary fraction of the left edge

for name, (mu, K) in CASES.items():
    d = ["*NODE, NSET=NALL"] + [f"{n}, {x:.8f}, {y:.8f}, 0." for n,x,y in cn+tn]
    for es, el in (("WEDGE", ce), ("TARGET", te)):
        d += [f"*ELEMENT, TYPE=CPE4, ELSET={es}"] + [", ".join(map(str, e)) for e in el]
    d += ["*NSET, NSET=NTARGET"] + [f"{n}," for n,_,_ in tn]
    d += ["*NSET, NSET=NLEFT"] + [f"{n}," for n in left]
    # grounded springs in x, total stiffness K
    eid = 2001
    for n, w in zip(left, weight):
        d += [f"*ELEMENT, TYPE=SPRING1, ELSET=SP{n}", f"{eid}, {n}",
              f"*SPRING, ELSET=SP{n}", "1", f"{K*w:.6f}"]
        eid += 1
    d += ["*MATERIAL, NAME=STEEL", "*ELASTIC", f"{E}, {nu}",
          "*DENSITY", f"{G/(area*t):.8f}",          # used with g = 1
          "*SOLID SECTION, ELSET=WEDGE, MATERIAL=STEEL", f"{t}",
          "*SOLID SECTION, ELSET=TARGET, MATERIAL=STEEL", f"{t}",
          "*SURFACE, NAME=SLAVE, TYPE=ELEMENT"] + [f"{e}, S1" for e in range(1, 21)]
    d += ["*SURFACE, NAME=MASTER, TYPE=ELEMENT"] + [f"{e[0]}, S3" for e in te[27:]]
    d += ["*SURFACE INTERACTION, NAME=INT",
          "*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR", "1.e7"]
    if mu > 0:
        d += ["*FRICTION", f"{mu}, 1.e6"]
    d += ["*CONTACT PAIR, INTERACTION=INT, TYPE=SURFACE TO SURFACE", "SLAVE, MASTER",
          "*BOUNDARY", "NTARGET, 1, 2",
          "*STEP, NLGEOM, INC=1000", "*STATIC", "0.05, 1.0, 1.e-6, 0.1",
          "*DLOAD", "WEDGE, GRAV, 1.0, 0., -1., 0.",
          "*CLOAD"] + [f"{n}, 1, {F*w:.6f}" for n,w in zip(left, weight)]
    d += ["*NODE PRINT, NSET=NLEFT", "U", "*NODE FILE", "U",
          "*EL FILE", "S", "*CONTACT FILE", "CDIS, CSTR", "*END STEP"]
    open(f"wedge_{name}.inp", "w").write("\n".join(d) + "\n")
