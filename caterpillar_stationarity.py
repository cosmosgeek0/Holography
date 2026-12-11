"""Local AdS3 network root calculation; not a search for a global entropy minimum.

Python + NumPy only. Coordinates are (t,x,log z). Newton solves analytic
grad(length)=0, including its timelike directions. Admissibility checks evaluate
analytic one/two-variable extremum candidates in floating point, not intervals.
"""
import json
import math
import numpy as np

C0 = math.log(27 / 16)
CY = 3 * math.log(2 / math.sqrt(3))
CUTOFF = 1e-8
LD = np.longdouble


def neg_inner(a, b, gram):
    return a @ gram @ b


def sij(a, b):
    return (a[1]-b[1])**2 - (a[0]-b[0])**2


def value_grad(p, boundary, leaves, edges):
    p = np.asarray(p).reshape(-1, 3)
    z = np.exp(p[:, 2])
    g = np.zeros_like(p)
    value, lengths = 0.0, []
    if not np.all(np.isfinite(z)):
        raise ValueError("nonfinite coordinates")
    for v, i in leaves:
        dt, dx = p[v, :2] - boundary[i]
        den = dx*dx + z[v]*z[v] - dt*dt
        if den <= 0:
            raise ValueError("boundary leg is not spacelike")
        value += math.log(den / (z[v]*CUTOFF))
        g[v] += [-2*dt/den, 2*dx/den, 2*z[v]*z[v]/den-1]
    for v, w in edges:
        dt, dx = p[v, :2] - p[w, :2]
        zw = z[v]*z[w]
        k = (z[v]**2+z[w]**2+dx*dx-dt*dt)/(2*zw)
        if k <= 1 + 1e-13:
            raise ValueError("bulk edge is null, timelike, or collapsed")
        den = math.sqrt((k-1)*(k+1))
        length = math.acosh(k)
        value += length
        lengths.append(length)
        g[v] += np.array([-dt/zw, dx/zw, z[v]/z[w]-k])/den
        g[w] += np.array([dt/zw, -dx/zw, z[w]/z[v]-k])/den
    return value, g.ravel(), lengths


def solve(initial, boundary, leaves, edges, tol=2e-12, maxiter=80):
    p = np.array(initial, dtype=float).reshape(-1, 3)
    for it in range(maxiter):
        value, g, lengths = value_grad(p, boundary, leaves, edges)
        scale = np.column_stack((np.exp(p[:, 2]), np.exp(p[:, 2]),
                                 np.ones(len(p)))).ravel()
        force = scale*g
        residual = float(np.max(np.abs(force)))
        if residual < tol:
            return p, {"iterations": it, "force_residual": residual,
                       "coordinate_residual": float(np.max(np.abs(g))),
                       "length": value, "bulk_lengths": lengths}
        # Central differences of the ANALYTIC gradient; scale each coordinate
        # by its local proper-frame size. This is a root Jacobian, not a descent
        # Hessian assumed positive definite.
        jac = np.empty((len(g), len(g)))
        for j in range(len(g)):
            step = 2e-5 * scale[j]
            plus, minus = p.ravel().copy(), p.ravel().copy()
            plus[j] += step
            minus[j] -= step
            gp = value_grad(plus, boundary, leaves, edges)[1]
            gm = value_grad(minus, boundary, leaves, edges)[1]
            jac[:, j] = scale*(gp-gm)/(4e-5)
        jac = (jac+jac.T)/2
        direction = np.linalg.solve(jac, -force)
        direction /= max(1.0, float(np.max(np.abs(direction))))
        merit = np.linalg.norm(force)
        accepted = False
        for back in range(28):
            alpha = 0.5**back
            trial = p.ravel() + alpha*scale*direction
            try:
                new_g = value_grad(trial, boundary, leaves, edges)[1]
                new_merit = np.linalg.norm(scale*new_g)
            except (ValueError, OverflowError, FloatingPointError):
                continue
            if new_merit < merit*(1-1e-4*alpha):
                p = trial.reshape(-1, 3)
                accepted = True
                break
        if not accepted:
            raise RuntimeError(f"root line search stalled at residual {residual:g}")
    raise RuntimeError(f"root iteration limit, residual {residual:g}")


def segments(p, boundary, leaves, edges):
    # Use a stable invariant Gram matrix instead of subtracting large embedding
    # coordinates near z=0. It stores MINUS the ambient inner product.
    pp, bb = np.asarray(p, dtype=LD), np.asarray(boundary, dtype=LD)
    zz = np.exp(pp[:, 2])
    n, m = len(p), len(boundary)
    gram = np.zeros((n+m, n+m), dtype=LD)
    for v in range(n):
        for w in range(n):
            dt, dx = pp[v, :2]-pp[w, :2]
            gram[v, w] = 1+((zz[v]-zz[w])**2+dx*dx-dt*dt)/(2*zz[v]*zz[w])
        for i in range(m):
            dt, dx = pp[v, :2]-bb[i]
            gram[v, n+i] = gram[n+i, v] = (dx*dx+zz[v]**2-dt*dt)/(2*zz[v])
    for i in range(m):
        for j in range(m):
            gram[n+i, n+j] = sij(bb[i], bb[j])/2
    basis = np.eye(n+m, dtype=LD)
    points, nulls = basis[:n], basis[n:]
    segs, outgoing = [], [[] for _ in p]
    for v, i in leaves:
        tangent = nulls[i]/gram[v, n+i]-points[v]
        segs.append((points[v], tangent, math.inf, {v}, i))
        outgoing[v].append(tangent)
    for v, w in edges:
        k = gram[v, w]
        sh = np.sqrt((k-1)*(k+1))
        tangent = (points[w]-k*points[v])/sh
        segs.append((points[v], tangent, float(np.arccosh(k)), {v, w}, None))
        outgoing[v].append(tangent)
        outgoing[w].append((points[v]-k*points[w])/sh)
    angle = max((abs(float(-neg_inner(a, b, gram))+0.5) for us in outgoing
                 for j, a in enumerate(us) for b in us[j+1:]), default=0.)
    return segs, angle, gram, nulls


def pair_min(first, second, gram):
    """Exact stationary-point list for -X(s).Y(t), evaluated numerically."""
    x, vx, lx, _, _ = first
    y, vy, ly, _, _ = second
    a, b, c, d = [neg_inner(x, y, gram), neg_inner(vx, y, gram),
                  neg_inner(x, vy, gram), neg_inner(vx, vy, gram)]
    uhi = LD(1) if math.isinf(lx) else np.tanh(LD(lx))
    vhi = LD(1) if math.isinf(ly) else np.tanh(LD(ly))
    candidates = []

    def add(u, v):
        if 0 <= u <= uhi and 0 <= v <= vhi and abs(u) < 1 and abs(v) < 1:
            candidates.append(neg_inner(x+u*vx, y+v*vy, gram)
                              /np.sqrt((1-u*u)*(1-v*v)))

    for u in (LD(0), uhi):
        for v in (LD(0), vhi):
            add(u, v)
        if u < 1 and abs(a+b*u) > 1e-25:
            add(u, -(c+d*u)/(a+b*u))
    for v in (LD(0), vhi):
        if v < 1 and abs(a+c*v) > 1e-25:
            add(-(b+d*v)/(a+c*v), v)
    rr, ss = a*c-b*d, a*a+c*c-b*b-d*d
    roots = np.roots([float(rr), float(ss), float(rr)]) if abs(rr) > 1e-22 else []
    for root in roots:
        if abs(root.imag) < 1e-9:
            v = LD(root.real)
            if abs(a+c*v) > 1e-25:
                add(-(b+d*v)/(a+c*v), v)
    # Distinct leaf endpoints make these asymptotic numerators positive.
    if uhi == 1 and min(neg_inner(x+vx, y, gram),
                       neg_inner(x+vx, y+vhi*vy, gram)) < 0:
        return -math.inf
    if vhi == 1 and min(neg_inner(x, y+vy, gram),
                       neg_inner(x+uhi*vx, y+vy, gram)) < 0:
        return -math.inf
    return float(min(candidates))


def wedge_defect(seg, pi, pj, i, j, invariant, gram):
    x, v, length, _, leaf = seg
    a, b, c, d = [neg_inner(x, pi, gram), neg_inner(v, pi, gram),
                  neg_inner(x, pj, gram), neg_inner(v, pj, gram)]
    # For a leaf, x+v is exactly P_leaf/(-x.P_leaf). Evaluate it directly,
    # rather than subtract two nearly equal coefficients near the boundary.
    ap, am = neg_inner(x+v, pi, gram), neg_inner(x-v, pi, gram)
    cp, cm = neg_inner(x+v, pj, gram), neg_inner(x-v, pj, gram)
    ep, em, const = ap*cp/4, am*cm/4, (ap*cm+am*cp)/4
    vals = [a*c]
    if math.isinf(length):
        if ep < 0:
            return -math.inf
        if ep == 0:
            vals.append(const)
    else:
        vals.append(ep*np.exp(2*LD(length))+em*np.exp(-2*LD(length))+const)
    if ep > 0 and em > 0:
        s = np.log(em/ep)/4
        if s >= 0 and (math.isinf(length) or s <= length):
            vals.append(2*np.sqrt(ep*em)+const)
    return float((2*min(vals)-invariant)/invariant)


def check(p, boundary, leaves, edges):
    segs, angle, gram, nulls = segments(p, boundary, leaves, edges)
    allmins, separated = [], []
    for i, first in enumerate(segs):
        for second in segs[i+1:]:
            val = pair_min(first, second, gram)
            allmins.append(val)
            if not first[3].intersection(second[3]):
                separated.append(val)
    defects, sides = [], []
    for i in range(len(boundary)):
        j = (i+1) % len(boundary)
        invariant = LD(sij(boundary[i], boundary[j])/2)
        for seg in segs:
            defects.append(wedge_defect(seg, nulls[i], nulls[j], i, j, invariant, gram))
        lo, hi = sorted((i, j))
        dt, dx = boundary[hi]-boundary[lo]
        radius = math.sqrt(dx*dx-dt*dt)/2
        beta, gamma = dt/dx, dx/(2*radius)
        center = (boundary[lo]+boundary[hi])/2
        for t, x, logz in p:
            tp = gamma*((t-center[0])-beta*(x-center[1]))
            xp = gamma*((x-center[1])-beta*(t-center[0]))
            rho = math.sqrt(xp*xp+math.exp(2*logz))
            sides.append(radius-abs(tp)-rho if j == 0 else rho-radius-abs(tp))
    order = bool(np.all(np.diff(boundary[:, 1]+boundary[:, 0]) > 0)
                 and np.all(np.diff(boundary[:, 1]-boundary[:, 0]) > 0))
    return {"boundary_spacelike_order": order, "angle_error": angle,
            "min_pair_cosh": min(allmins),
            "min_nonincident_pair_cosh": min(separated, default=None),
            "min_normalized_wedge_defect": min(defects),
            "min_vertex_central_wedge_margin": min(sides)}


def emit(name, p, boundary, leaves, edges, result, expected=None, **extra):
    record = {"case": name, **result, **check(p, boundary, leaves, edges), **extra}
    if expected is not None:
        record["analytic_length_error"] = result["length"]-expected
    record["vertices_t_x_z"] = [[float(t), float(x), math.exp(y)] for t, x, y in p]
    print(json.dumps(record, allow_nan=False), flush=True)
    assert record["boundary_spacelike_order"]
    assert record["angle_error"] < 1e-7
    assert record["min_pair_cosh"] >= 1-1e-8
    assert record["min_normalized_wedge_defect"] >= -1e-8
    assert record["min_vertex_central_wedge_margin"] > 0


def controls():
    boundary = np.array([[0., -1.], [0., 0.], [0., 1.]])
    leaves, edges = [(0, i) for i in range(3)], []
    p, out = solve([[.02, .03, math.log(.6)]], boundary, leaves, edges)
    expected = math.log(2/CUTOFF**3)+CY
    emit("tripod", p, boundary, leaves, edges, out, expected)
    assert abs(out["length"]-expected) < 1e-8
    boundary = np.array([[0., x] for x in (-3., -1., 1., 3.)])
    leaves, edges = [(0, 0), (0, 1), (1, 2), (1, 3)], [(0, 1)]
    start = np.array([[0., -1.1, math.log(1.3)], [0., 1.1, math.log(1.3)]])
    p, out = solve(start, boundary, leaves, edges)
    expected = math.log(16/CUTOFF**4)+math.acosh(7)-C0
    emit("double_y", p, boundary, leaves, edges, out, expected)
    assert abs(out["length"]-expected) < 1e-8
    boost, gamma = .3, 1/math.sqrt(1-.3**2)
    boosted_boundary = boundary.copy()
    boosted_boundary[:, 0] = gamma*boost*boundary[:, 1]
    boosted_boundary[:, 1] = gamma*boundary[:, 1]
    start = p.copy()
    start[:, 0], start[:, 1] = gamma*boost*p[:, 1], gamma*p[:, 1]
    start[0, 0] += .002
    p, out = solve(start, boosted_boundary, leaves, edges)
    emit("boosted_double_y", p, boosted_boundary, leaves, edges, out, expected)
    assert abs(out["length"]-expected) < 1e-8


def family(h, eta=0.):
    return np.array([[0., -5.], [0., -3.], [eta*h, -3.+h],
                     [0., 1.], [0., 3.], [-eta*h, 3.+h]])


def chain_rhs(boundary):
    def length(i, j):
        return math.log(sij(boundary[i], boundary[j])/CUTOFF**2)
    def leg(i, j, k):
        return math.log(2*math.sqrt(sij(boundary[i], boundary[j])
                                   *sij(boundary[i], boundary[k]))
                        /(CUTOFF*math.sqrt(sij(boundary[j], boundary[k]))))
    d = common_perpendicular(boundary)[2]
    return length(0, 1)+length(3, 4)+leg(2, 0, 1)+leg(5, 3, 4)+d


def matrix_point(q):
    if q[1, 1] <= 0:
        raise ValueError("point leaves the chosen Poincare chart")
    u, v = q[0, 1]/q[1, 1], q[1, 0]/q[1, 1]
    return [(u-v)/2, (u+v)/2, -math.log(q[1, 1])]


def geodesic_point(boundary, i, j, s):
    t, x = boundary[:, 0], boundary[:, 1]
    rays = [np.outer([x[k]+t[k], 1.], [x[k]-t[k], 1.]) for k in (i, j)]
    return matrix_point((math.exp(s)*rays[0]+math.exp(-s)*rays[1])
                        /math.sqrt(sij(boundary[i], boundary[j])))


def common_perpendicular(boundary):
    def ss(i, j):
        return sij(boundary[i], boundary[j])
    a, b, c, d = ss(0, 3), ss(0, 4), ss(1, 3), ss(1, 4)
    s, t = .25*math.log(d*c/(a*b)), .25*math.log(d*b/(a*c))
    distance = math.acosh((math.sqrt(a*d)+math.sqrt(b*c))/math.sqrt(ss(0, 1)*ss(3, 4)))
    return s, t, distance


def phase_check(boundary):
    """ABCACB with HRT spines12/45: all five nonbranching port pairings."""
    def length(i, j):
        return math.log(sij(boundary[i], boundary[j])/CUTOFF**2)
    def leg(i, j, k):
        return math.log(2*math.sqrt(sij(boundary[i], boundary[j])
                                   *sij(boundary[i], boundary[k]))
                        /(CUTOFF*math.sqrt(sij(boundary[j], boundary[k]))))
    def foot(i, j, k):
        s = .5*math.log(sij(boundary[i], boundary[k])/sij(boundary[i], boundary[j]))
        return geodesic_point(boundary, j, k, s), s
    s, t, d = common_perpendicular(boundary)
    cuts = {"direct36": length(2, 5),
            "both_to12": leg(2, 0, 1)+leg(5, 0, 1),
            "both_to45": leg(2, 3, 4)+leg(5, 3, 4),
            "chain_beta": leg(2, 0, 1)+leg(5, 3, 4)+d,
            "chain_alpha": leg(2, 3, 4)+leg(5, 0, 1)+d}
    fp, sp = foot(2, 0, 1)
    fq, tq = foot(5, 3, 4)
    points = np.array([geodesic_point(boundary, 0, 1, s),
                       geodesic_point(boundary, 3, 4, t), fp, fq])
    segs, _, gram, nulls = segments(points, boundary, [(2, 2), (3, 5)], [(0, 1)])
    pair = min(pair_min(a, b, gram) for i, a in enumerate(segs) for b in segs[i+1:])
    wedge = min(wedge_defect(s, nulls[i], nulls[j], i, j,
                            LD(sij(boundary[i], boundary[j])/2), gram)
                for s in segs for i, j in ((0, 1), (3, 4)))
    ports = bool(sp < s and tq < t)
    phase_margins = [length(0, 4)+length(1, 3)-length(0, 1)-length(3, 4),
                     length(0, 1)+length(2, 5)-length(1, 2)-length(0, 5),
                     length(2, 5)+length(3, 4)-length(2, 3)-length(4, 5)]
    cut_margin = min(v-cuts["chain_beta"] for k, v in cuts.items() if k != "chain_beta")
    assert min(phase_margins) > 0 and cut_margin > 0 and ports
    assert pair > 1 and wedge >= -1e-8
    return {"hrt_phase": "A0B0C0", "hrt_alternative_margins": phase_margins,
            "ewcs_selected": "chain_beta", "ewcs_other_cut_margin": cut_margin,
            "chain_min_pair_cosh": pair, "chain_wedge_defect": wedge,
            "chain_port_order": ports}


def static_frames(parameters):
    def aa(length):
        return np.diag([math.exp(length/2), math.exp(-length/2)])
    def rr(theta):
        c, s = math.cos(theta/2), math.sin(theta/2)
        return np.array([[c, s], [-s, c]])
    ll, lm, lr = [-math.log(v) for v in parameters]
    frames = [np.eye(2), aa(ll)]
    frames.append(frames[-1] @ rr(math.pi/3) @ aa(lm))
    frames.append(frames[-1] @ rr(-math.pi/3) @ aa(lr))
    return frames


def paired_frames(left, right):
    fl, fr = static_frames(left), static_frames(right)
    reflection = np.diag([-1., 1.])
    points = np.array([matrix_point((reflection @ a @ reflection)
                                   @ (reflection @ b @ reflection).T)
                       for a, b in zip(fl, fr)])
    rays = [(1, math.sqrt(3)), (0, 1/math.sqrt(3)), (0, -1/math.sqrt(3)),
            (2, -math.sqrt(3)), (3, -math.sqrt(3)), (3, math.sqrt(3))]
    boundary = []
    for j, q in rays:
        vl, vr = fl[j] @ [q, 1.], fr[j] @ [q, 1.]
        u, v = -vl[0]/vl[1], -vr[0]/vr[1]
        boundary.append([(u-v)/2, (u+v)/2])
    return points, np.array(boundary)


def paired_frame_control(leaves, edges):
    left, right = (.1, .2, .01), (.01, .4, .1)
    p, boundary = paired_frames(left, right)
    expected = 0.
    for pars in (left, right):
        sp, sb = paired_frames(pars, pars)
        expected += value_grad(sp, sb, leaves, edges)[0]/2
    value, grad, lengths = value_grad(p, boundary, leaves, edges)
    scale = np.column_stack((np.exp(p[:, 2]), np.exp(p[:, 2]), np.ones(4))).ravel()
    out = {"iterations": 0, "force_residual": float(np.max(np.abs(scale*grad))),
           "coordinate_residual": float(np.max(np.abs(grad))),
           "length": value, "bulk_lengths": lengths}
    emit("paired_static_frames", p, boundary, leaves, edges, out, expected,
         left=left, right=right, chain_rhs_minus_saddle=chain_rhs(boundary)-value,
         phase_check=phase_check(boundary))
    assert np.max(np.abs(np.array(lengths)+.5*np.log(np.array(left)*right))) < 1e-9


def main():
    controls()  # No caterpillar computation proceeds before analytic validation.
    leaves = [(0, 1), (0, 2), (1, 0), (2, 3), (3, 4), (3, 5)]
    edges = [(0, 1), (1, 2), (2, 3)]
    radius = math.sqrt(8)
    s = math.atanh((8/3)/radius)-math.log(math.sqrt(3))
    center_z = radius/math.cosh(s)
    p = np.array([[0., -2.95, math.log(math.sqrt(3)*.1/2)],
                  [0., -1-radius*math.tanh(s), math.log(center_z)],
                  [0., -1+radius*math.tanh(s), math.log(center_z)],
                  [0., 3.05, math.log(math.sqrt(3)*.1/2)]])
    old_h = .1
    for h in (.1, .03, .01):
        for v, x in ((0, -3.), (3, 3.)):
            p[v, 1] = x+(p[v, 1]-x)*h/old_h
            p[v, 2] += math.log(h/old_h)
        boundary = family(h)
        p, out = solve(p, boundary, leaves, edges)
        emit("static_caterpillar", p, boundary, leaves, edges, out,
             h=h, eta=0., chain_rhs_minus_saddle=chain_rhs(boundary)-out["length"],
             phase_check=phase_check(boundary))
        old_h = h
    for eta in (.1, .25, .5):
        boundary = family(.01, eta)
        p, out = solve(p, boundary, leaves, edges)
        emit("deformed_caterpillar", p, boundary, leaves, edges, out,
             h=.01, eta=eta, chain_rhs_minus_saddle=chain_rhs(boundary)-out["length"],
             phase_check=phase_check(boundary))
    paired_frame_control(leaves, edges)


if __name__ == "__main__":
    main()
