"""Independent arbitrary-precision march and panel-tree fold for 4×4 RFFQM."""

from collections import deque
from itertools import combinations

import mpmath as mp
import numpy as np

from .adapter import RFFQM, boundary_vertices, input_crease
from .geometry import GeometryError, TOLERANCE
from .near_closure_creases import interior_creases


PRECISIONS = (55, 85)


def miura_seed(x, variable_names, rows, columns):
    """Rebuild Miura-referenced boundary inputs at the current working precision.

    Only the boundary parameter arithmetic is specialized here. The independent
    march, hinge propagation and contact predicates are shared by all families.
    Inputs are the exact saved binary floats; pi and sums are evaluated by mp.
    """
    if variable_names is None:
        raise ValueError("Miura precision reconstruction requires the parameter names")
    p = dict(zip(variable_names, map(mp.mpf, x), strict=True))
    alpha = p["alpha"]
    left = [p.get(f"left_{i}", p.get("a")) for i in range(rows)]
    bottom = [p.get(f"bottom_{j}", p.get("b")) for j in range(columns)]
    if p.get("t", 0):
        if columns != 4:
            raise ValueError("The redistribution parameter requires four columns")
        bottom = [p["b"] * (1 + sign*p["t"]) for sign in (1, 1, -1, -1)]
    pairs = [[alpha, alpha] for _ in range(rows+1)]
    for i in range(1, rows):
        for sector, name in enumerate(("alpha", "beta")):
            pairs[i][sector] += p.get(f"left_offset_{i}_{name}", 0)
    for j in range(1, columns+1):
        reference = mp.pi-alpha if j % 2 else alpha
        pair = [reference, reference]
        for sector, name in enumerate(("alpha", "beta")):
            if f"bottom_offset_{j}_{name}" in p:
                pair[sector] += p[f"bottom_offset_{j}_{name}"]
            elif j == 2:
                pair[sector] += p.get("delta", 0) + (1 if sector == 0 else -1)*p.get("s", 0)
            if j == 3:
                pair[sector] += p.get("delta2", 0)
        pairs.append(pair)
    return [*left, *bottom, *(value for pair in pairs for value in pair)]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def cross(a, b):
    return mp.matrix([a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]])


def norm(a):
    return mp.sqrt(dot(a, a))


def unit(a):
    size = norm(a)
    if not size:
        raise GeometryError("Zero direction in independent geometry")
    return a/size


def gamma_value(gamma):
    return +mp.pi if gamma == np.pi else mp.mpf(float(gamma))


def mu(a, b, sign):
    denominator = mp.cos(b)-sign*mp.cos(a)
    if not denominator:
        raise GeometryError("Singular multiplier in independent march")
    return (mp.cos(a-b)-sign)/denominator


def flat_march(x, boundary_signs, rows=4, columns=4):
    """Recompute the compatibility equations and positions from binary inputs."""
    a, b, s = ({}, {}, {})
    seed = boundary_vertices(rows, columns)
    lengths = rows+columns
    for k, ij in enumerate(seed):
        a[ij], b[ij] = map(mp.mpf, x[lengths+2*k:lengths+2*k+2])
        s[ij] = boundary_signs[k]
    for i in range(1, rows+1):
        for j in range(1, columns+1):
            sw, north, east = (i-1, j-1), (i, j-1), (i-1, j)
            total = a[sw] + mp.pi-b[north] + b[east]
            product = (mu(a[sw], mp.pi-b[sw], -s[sw])
                       * mu(mp.pi-b[north], mp.pi-a[north], s[north])
                       * mu(b[east], a[east], s[east]))
            sign = -int(mp.sign(product**2-1))
            cos_total = mp.cos(total)
            ratio = sign*(2*product-(product**2+1)*cos_total)/(2*product*cos_total-(product**2+1))
            if not (mp.pi < total < 2*mp.pi and -1 < ratio < 1 and sign):
                raise GeometryError(f"Independent angle march fails at ({i},{j})")
            a[i, j], b[i, j], s[i, j] = total-mp.pi, mp.pi-mp.acos(ratio), sign
    points = {(0, 0): mp.matrix([0, 0, 0])}
    for side in ("left", "bottom"):
        angle = mp.pi/2 if side == "left" else mp.pi/2-a[0, 0]
        origin = (0, 0)
        for k in range(rows if side == "left" else columns):
            index = (k+1, 0) if side == "left" else (0, k+1)
            length = mp.mpf(x[k if side == "left" else k+rows])
            points[index] = points[origin] + length*mp.matrix([mp.cos(angle), mp.sin(angle), 0])
            angle += a[index]-b[index] if side == "left" else mp.pi-a[index]-b[index]
            origin = index
    for i in range(1, rows+1):
        for j in range(1, columns+1):
            sw, north, east = (i-1, j-1), (i, j-1), (i-1, j)
            an, ae = mp.pi-b[north], b[east]
            total = a[sw] + an + ae
            lv, lh = norm(points[north]-points[sw]), norm(points[east]-points[sw])
            length = (-mp.sin(an)*lv + mp.sin(a[sw]+an)*lh)/mp.sin(total)
            other = (mp.sin(a[sw]+ae)*lv - mp.sin(ae)*lh)/mp.sin(total)
            if min(length, other) <= 0:
                raise GeometryError(f"Independent flat march has a nonpositive edge at ({i},{j})")
            u, v, _ = unit(points[sw]-points[east])
            points[i, j] = points[east] + length*mp.matrix(
                [mp.cos(ae)*u+mp.sin(ae)*v, -mp.sin(ae)*u+mp.cos(ae)*v, 0])
    return ([points[i, j] for i in range(rows+1) for j in range(columns+1)],
            tuple(s[i, j] for i in range(1, rows) for j in range(1, columns)))


def crease_multipliers(flat, creases, signs, epsilon, rows=4, columns=4):
    """Propagate tangent-half-angle factors and check all alternate paths."""
    by_edge = {edge.vertices: i for i, edge in enumerate(creases)}
    graph = [[] for _ in creases]
    stride = columns+1
    for i in range(1, rows):
        for j in range(1, columns):
            k = stride*i+j
            neighbors = [k+1, k+stride, k-1, k-stride]
            e, n, w, s = [by_edge[tuple(sorted((k, v)))] for v in neighbors]
            ray = [flat[v]-flat[k] for v in neighbors]
            a, b = [mp.atan2(norm(cross(u, v)), dot(u, v)) for u, v in zip(ray[:2], ray[1:3])]
            sign = signs[(i-1)*(columns-1)+j-1]
            trig = mp.cos if sign == -1 else mp.sin
            kappa = mp.sign(sign*mp.cos(b)-mp.cos(a))*abs(trig((a+b)/2)/trig((a-b)/2))
            for u, v, ratio in ((w, e, -sign), (e, n, kappa), (n, s, sign)):
                if not ratio:
                    raise GeometryError(f"Independent hinge factor is zero at ({i},{j})")
                graph[u].append((v, ratio))
                graph[v].append((u, 1/mp.mpf(ratio)))
    start = by_edge[input_crease(columns)]
    k = {start: mp.mpf(1)}
    queue = deque([start])
    max_gap = 0
    while queue:
        i = queue.popleft()
        for j, ratio in graph[i]:
            estimate = k[i]*ratio
            if j not in k:
                k[j] = estimate
                queue.append(j)
            max_gap = max(max_gap, abs(estimate/k[j]-1))
    if len(k) != len(creases) or max_gap > epsilon:
        raise GeometryError(f"Independent signed hinge propagation disagrees ({float(max_gap):g})")
    return [k[i] for i in range(len(creases))], float(max_gap)


def rotation(axis, sine, cosine):
    x, y, z = axis
    skew = mp.matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return cosine*mp.eye(3) + (1-cosine)*(axis*axis.T) + sine*skew


class PreciseMesh:
    """Use independent rigid panel transforms rooted at the physical anchor."""

    def __init__(self, x, model, digits, *, variable_names=None):
        self.digits = digits
        self.faces = model.faces.tolist()
        self.creases = interior_creases(model.faces)
        self.input_crease = input_crease(model.panel_columns)
        rows, columns = model.panel_rows, model.panel_columns
        with mp.workdps(digits):
            self.epsilon = mp.mpf(10)**(15-digits)
            if hasattr(model, "boundary_signs"):
                seed = list(map(mp.mpf, x))
                self.boundary_signs = model.boundary_signs
                expected_signs = model.interior_signs
                self.seed_record = {"representation": "absolute boundary inputs", "input_vector": list(map(float, x))}
            else:
                seed = miura_seed(x, variable_names, rows, columns)
                double_seed = np.r_[model.left_lengths, model.bottom_lengths, model.boundary_sectors.ravel()]
                seed_gap = float(np.max(abs(np.array(list(map(float, seed))) - double_seed)))
                seed_roundoff = 8*np.finfo(float).eps*max(1., float(np.max(abs(double_seed))))
                if seed_gap > seed_roundoff:
                    raise GeometryError("Independent Miura boundary inputs differ from the original design")
                self.boundary_signs = tuple(int(model._engine.sigmas[i,j]) for i,j in boundary_vertices(rows,columns))
                expected_signs = tuple(map(int, model._engine.sigmas[1:rows,1:columns].ravel()))
                self.seed_record = {"representation": "independent Miura parameter arithmetic",
                                    "variable_names": list(variable_names), "input_vector": list(map(float, x)),
                                    "max_seed_difference_from_float64": seed_gap,
                                    "boundary_roundoff_check_limit": seed_roundoff}
            self.seed_record["absolute_seed_decimal"] = [mp.nstr(value, digits) for value in seed]
            flat, signs = flat_march(seed, self.boundary_signs, rows, columns)
            self.interior_signs = signs
            if signs != expected_signs:
                raise GeometryError("Independent march changed the interior mode")
            origin, x_vertex, _, y_vertex = [flat[i] for i in self.faces[-1]]
            x_axis = unit(x_vertex-origin)
            z_axis = unit(cross(x_axis, y_vertex-origin))
            y_axis = cross(z_axis, x_axis)
            frame = mp.matrix([list(axis) for axis in (x_axis, y_axis, z_axis)])
            self.flat = [frame*(v-origin) for v in flat]
            self.scale = max(norm(v-u) for u, v in combinations(self.flat, 2))
            self.flat_agreement_scaled = float(np.max(abs(float_vertices(self.flat)-model.flat_vertices)))/float(self.scale)
            # The established general-mode checker deliberately reconstructs
            # ill-conditioned float64 marches from their exact boundary inputs.
            # Record that static discrepancy; do not require its corrected mesh
            # to reproduce float64 marching error. The newly supported Miura
            # families additionally require agreement with their valid flat path.
            if not hasattr(model, "boundary_signs") and self.flat_agreement_scaled > TOLERANCE:
                raise GeometryError("Independent input reconstruction changed the flat geometry")
            self.factors, self.hinge_cycle_residual = crease_multipliers(
                self.flat, self.creases, signs, self.epsilon, rows, columns)
            edges = [[] for _ in self.faces]
            for i, c in enumerate(self.creases):
                edges[c.right_face].append((c.left_face, i, 1))
                edges[c.left_face].append((c.right_face, i, -1))
            root = len(self.faces)-1
            queue, seen, self.tree = deque([root]), {root}, []
            while queue:
                p = queue.popleft()
                for q, i, direction in edges[p]:
                    if q in seen:
                        continue
                    u, v = map(self.flat.__getitem__, self.creases[i].vertices)
                    self.tree.append((p, q, i, direction, u, unit(v-u)))
                    seen.add(q)
                    queue.append(q)

    def fold(self, gamma):
        """Return precise folded coordinates and maximum panel-to-panel closure error."""
        with mp.workdps(self.digits):
            if gamma == 0 or gamma == np.pi:
                rotations = [(0, 1 if gamma == 0 else -1)]*len(self.factors)
            else:
                t = -mp.tan(gamma_value(gamma)/2)
                rotations = [(2*h/(1+h*h), (1-h*h)/(1+h*h)) for h in (k*t for k in self.factors)]
            transforms = {len(self.faces)-1: (mp.eye(3), mp.zeros(3, 1))}
            for p, q, i, direction, u, axis in self.tree:
                r, v = transforms[p]
                sine, cosine = rotations[i]
                local = rotation(axis, direction*sine, cosine)
                transforms[q] = (r*local, v+r*(u-local*u))
            glued = [None]*len(self.flat)
            error = 0
            for face_id, face in enumerate(self.faces):
                r, t = transforms[face_id]
                for i in face:
                    v = r*self.flat[i]+t
                    if glued[i] is None:
                        glued[i] = v
                    else:
                        error = max(error, norm(glued[i]-v)/self.scale)
            if error > self.epsilon:
                raise GeometryError(f"Independent panel transforms do not close at gamma={gamma}: {float(error):g}")
            return glued, float(error)

    def motion_record(self, gamma, folded, closure_error):
        with mp.workdps(self.digits):
            panels = [[folded[i] for i in face] for face in self.faces]
            normals = [unit(cross(p[1]-p[0], p[3]-p[0])) for p in panels]
            signed = []
            for c in self.creases:
                a, b = map(folded.__getitem__, c.vertices)
                right, left = normals[c.right_face], normals[c.left_face]
                signed.append(mp.atan2(dot(unit(b-a), cross(right, left)), dot(right, left)))
            input_id = next(i for i, c in enumerate(self.creases) if c.vertices == self.input_crease)
            g = gamma_value(gamma)
            expected = [-2*mp.atan(k*mp.tan(g/2)) if gamma != np.pi else -mp.sign(k)*mp.pi
                        for k in self.factors]
            contact_error = abs(mp.atan2(mp.sin(signed[input_id]+g), mp.cos(signed[input_id]+g)))
            crease_error, index = max((abs(mp.atan2(mp.sin(a-b), mp.cos(a-b))), i)
                                     for i, (a, b) in enumerate(zip(signed, expected, strict=True)))
            rigidity, face_id = max((abs(norm(folded[j]-folded[i])/norm(self.flat[j]-self.flat[i])-1), f)
                                    for f, face in enumerate(self.faces) for i, j in combinations(face, 2))
            planarity = max(abs(dot(n, p[2]-p[0]))/self.scale for n, p in zip(normals, panels, strict=True))
            anchor = max(norm(folded[i]-self.flat[i])/self.scale for i in self.faces[-1])
            endpoint = max(abs(v[2])/self.scale for v in folded) if gamma in (0, np.pi) else 0
            values = {"panel_closure_error": closure_error, "rigidity_error": float(rigidity),
                      "planarity_error": float(planarity), "anchor_error": float(anchor),
                      "endpoint_plane_error": float(endpoint), "input_error_radians": float(contact_error),
                      "crease_error_radians": float(crease_error)}
            return {"gamma_radians": gamma, **values, "worst_rigidity_panel": face_id,
                    "worst_crease": self.creases[index].vertices, "input_rotation_radians": float(signed[input_id]),
                    "signed_rotations_radians": list(map(float, signed)), "passed": max(values.values()) <= self.epsilon}


def arccos_gamma(sigma, omega, alpha, beta):
    s, o, a, b = map(mp.mpf, (float(sigma), float(omega), float(alpha), float(beta)))
    co, prod, cross_term = mp.cos(o), mp.cos(a)*mp.cos(b)-s, mp.sin(a)*mp.sin(b)
    return float(mp.sign((s*mp.cos(b)-mp.cos(a))*o)*mp.acos((prod*co+cross_term)/(prod+cross_term*co)))


class PreciseArccosRFFQM(RFFQM):
    """Isolate arccos roundoff with the same float input mesh and propagation."""

    @staticmethod
    def _calc_angles_right(alpha, beta, sigma, omega):
        east = -sigma*omega
        north = arccos_gamma(sigma, east, alpha, beta)
        return east, north, omega, sigma*north

    @staticmethod
    def _calc_angles_up(alpha, beta, sigma, omega):
        north = sigma*omega
        east = arccos_gamma(-sigma, north, alpha, mp.pi-mp.mpf(float(beta)))
        return east, north, -sigma*east, omega


def float_vertices(vertices):
    return np.array([[float(v) for v in p] for p in vertices])
