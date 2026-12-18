"""Optional Numba kernels for convex shadow projection, bounded fitting and queries."""
import math

import numpy as np
from numba import njit


@njit(cache=True)
def project(receiver, vertices, directions, area, eps):
    """Clip each projected caster against the convex receiver in its local plane."""
    out = np.zeros(len(directions))
    # Clipping a convex polygon by one half-plane adds at most one vertex.
    a = np.empty((len(vertices)+len(receiver)+1, 2))
    b = np.empty_like(a)
    orientation = 0.
    for j in range(len(receiver)):
        orientation += receiver[j-1, 0]*receiver[j, 1] - receiver[j, 0]*receiver[j-1, 1]
    for k in range(len(directions)):
        if directions[k, 2] <= eps:
            continue
        sx = directions[k, 0]/directions[k, 2]
        sy = directions[k, 1]/directions[k, 2]
        n = len(vertices)
        for i in range(n):
            a[i, 0] = vertices[i, 0] - sx*vertices[i, 2]
            a[i, 1] = vertices[i, 1] - sy*vertices[i, 2]
        for j in range(len(receiver)):
            if n < 3:
                break
            x, y = receiver[j-1, 0], receiver[j-1, 1]
            u, v = receiver[j, 0]-x, receiver[j, 1]-y
            m = 0
            px, py = a[n-1, 0], a[n-1, 1]
            prev = orientation*(u*(py-y)-v*(px-x))
            for i in range(n):
                qx, qy = a[i, 0], a[i, 1]
                curr = orientation*(u*(qy-y)-v*(qx-x))
                # Guard nearly degenerate projections that violate convexity
                # through roundoff. Numba otherwise omits array bounds checks.
                if m + 2 > len(b):
                    raise ValueError("Nonconvex shadow projection")
                if (prev >= 0.) != (curr >= 0.):
                    t = prev/(prev-curr)
                    b[m, 0], b[m, 1] = px+t*(qx-px), py+t*(qy-py)
                    m += 1
                if curr >= 0.:
                    b[m, 0], b[m, 1] = qx, qy
                    m += 1
                px, py, prev = qx, qy, curr
            a, b = b, a
            n = m
        if n >= 3:
            twice = 0.
            for j in range(1, n-1):
                twice += ((a[j, 0]-a[0, 0])*(a[j+1, 1]-a[0, 1])
                          - (a[j, 1]-a[0, 1])*(a[j+1, 0]-a[0, 0]))
            out[k] = min(1., abs(twice)/(2.*area))
    return out


@njit(cache=True)
def _normal_equations(az, el, values, p):
    """Weighted biweight objective, J transpose J and negative gradient."""
    h = np.zeros((5, 5))
    g = np.zeros(5)
    cost = 0.
    for i in range(len(az)):
        x = ((az[i]-p[0]+180.) % 360.-180.) / p[2]
        y = (el[i]-p[1]) / p[3]
        f = 1.-x*x-y*y
        w = 1.+4.*values[i]
        if f <= 0.:
            cost += (w*values[i])**2
            continue
        residual = w*(values[i]-p[4]*f*f)
        cost += residual*residual
        dx = 4.*w*p[4]*f*x/p[2]
        dy = 4.*w*p[4]*f*y/p[3]
        jac = (dx, dy, dx*x, dy*y, w*f*f)
        for r in range(5):
            g[r] += jac[r]*residual
            for c in range(5):
                h[r, c] += jac[r]*jac[c]
    return cost, h, g


@njit(cache=True)
def fit(az, el, values, initial, lo, hi):
    """Projected Levenberg-Marquardt with analytic derivatives and active bounds."""
    p = initial.copy()
    cost, h, g = _normal_equations(az, el, values, p)
    damping = .001
    for _ in range(120):
        lhs, rhs = h.copy(), g.copy()
        for i in range(5):
            lhs[i, i] += damping*max(h[i, i], 1e-10)
            if (p[i] == lo[i] and g[i] < 0.) or (p[i] == hi[i] and g[i] > 0.):
                for j in range(5):
                    lhs[i, j] = lhs[j, i] = 0.
                lhs[i, i], rhs[i] = 1., 0.
        step = np.linalg.solve(lhs, rhs)
        candidate = np.minimum(hi, np.maximum(lo, p+step))
        trial, new_h, new_g = _normal_equations(az, el, values, candidate)
        if trial < cost:
            improvement = cost-trial
            cost, h, g, p = trial, new_h, new_g, candidate
            if improvement <= 1e-9*cost + 1e-18:
                break
            damping = max(1e-8, damping*.3)
        else:
            damping *= 10.
            if damping > 1e9:
                break
    return p


@njit(cache=True)
def query(az, el, params, gamma):
    """Combine only lobes with support at this sun position."""
    out = np.zeros(len(az))
    # Index the compact lobes by ten-degree azimuth sectors. Include every
    # lobe touching the sector and retain its original summation order.
    use_bins = len(az) >= 128 and len(params) >= 8
    bins = 36 if use_bins else 1
    indices = np.empty((bins, len(params)), dtype=np.int32)
    counts = np.zeros(bins, dtype=np.int32)
    for sector in range(bins):
        center = sector * 10. + 5.
        for j in range(len(params)):
            distance = abs((center - params[j, 0] + 180.) % 360. - 180.)
            if not use_bins or distance <= 5.000001 + max(.05, params[j, 2]):
                indices[sector, counts[sector]] = j
                counts[sector] += 1
    for k in range(len(az)):
        if not math.isfinite(az[k]):
            continue
        sector = min(35, int((az[k] % 360.) / 10.)) if use_bins else 0
        peak, total, log_clear = 0., 0., 0.
        for pos in range(counts[sector]):
            j = indices[sector, pos]
            y = (el[k]-params[j, 1])/max(.05, params[j, 3])
            if abs(y) >= 1.:
                continue
            x = ((az[k]-params[j, 0]+180.) % 360.-180.)/max(.05, params[j, 2])
            f = 1.-x*x-y*y
            if f > 0.:
                value = params[j, 4]*f*f
                peak = max(peak, value)
                total += value
                log_clear += math.log1p(-min(value, 1.-1e-12))
        out[k] = min(total, max(peak, -math.expm1(gamma*log_clear)))
    return out


@njit(cache=True)
def _angles(x, y, z):
    horizontal = math.hypot(x, y)
    az = math.degrees(math.atan2(x, y)) % 360. if horizontal >= 1e-10 else 0.
    return az, math.degrees(math.atan2(z, horizontal))


@njit(cache=True)
def _pair(face, center, basis, xy, area, caster, delta, az_grid, el_grid, eps):
    """Same 5 by 5 local grid, receiver grid and bounds as the SciPy path."""
    az0, el0 = _angles(delta[0], delta[1], delta[2])
    empty = np.array([az0, min(88., max(2., el0)), 1., 1., 0.])
    if caster[:, 2].max() <= face[:, 2].min()+eps:
        return empty, 0., 0.
    local = (caster-center) @ basis
    if local[:, 2].max() <= eps:
        return empty, 0., 0.
    # Clip any crossing edges to the receiver's sunward half-space.
    clipped = np.empty((2*len(local), 3))
    n = 0
    for i in range(len(local)):
        a, b = local[i-1], local[i]
        if (a[2] >= eps) != (b[2] >= eps):
            clipped[n] = a + (eps-a[2])/(b[2]-a[2])*(b-a)
            n += 1
        if b[2] >= eps:
            clipped[n] = b
            n += 1
    if n < 3:
        return empty, 0., 0.
    left, right, low, high = 180., -180., 90., -90.
    for a in face:
        for b in caster:
            x, y, z = b[0]-a[0], b[1]-a[1], b[2]-a[2]
            if x*x+y*y+z*z <= 1e-20:
                continue
            angle, height = _angles(x, y, z)
            offset = (angle-az0+180.) % 360.-180.
            left, right = min(left, offset), max(right, offset)
            low, high = min(low, height), max(high, height)
    left, right = max(-90., left), min(90., right)
    low, high = max(2., low), min(88., high)
    if right-left < .75:
        mid = (right+left)/2
        left, right = mid-.375, mid+.375
    if high-low < .75:
        mid = (high+low)/2
        low, high = max(2., mid-.375), min(88., mid+.375)
    span_az, span_el = max(.75, right-left), max(.75, high-low)
    pad_az, pad_el = max(.25, .15*span_az), max(.25, .15*span_el)
    grid_x = np.linspace(left-pad_az, right+pad_az, 5)
    grid_y = np.linspace(max(2., low-pad_el), min(88., high+pad_el), 5)
    az, el = np.empty(25+len(az_grid)), np.empty(25+len(el_grid))
    az[25:], el[25:] = az_grid, el_grid
    for i in range(25):
        az[i], el[i] = (az0+grid_x[i % 5]) % 360., grid_y[i//5]
    directions = np.empty((len(az), 3))
    for i in range(len(az)):
        u, v = math.radians(az[i]), math.radians(el[i])
        directions[i, 0] = math.cos(v)*math.sin(u)
        directions[i, 1] = math.cos(v)*math.cos(u)
        directions[i, 2] = math.sin(v)
    values = project(xy, clipped[:n], directions @ basis, area, eps)
    peak, mass = values.max(), values[25:].sum()
    if peak <= 1e-8:
        return np.array([az0, el0, max(.5, span_az/2), max(.5, span_el/2), 0.]), peak, mass
    u, v, w = 0., 0., 0.
    for i in range(len(values)):
        u += values[i]*math.sin(math.radians(az[i]))
        v += values[i]*math.cos(math.radians(az[i]))
        w += values[i]*el[i]
    mean_az = math.degrees(math.atan2(u, v)) % 360.
    mean_el = w/values.sum()
    wa, we = .75*span_az, .75*span_el
    for i in range(len(values)):
        if values[i] > max(1e-8, .02*peak):
            wa = max(wa, 1.55*abs((az[i]-mean_az+180.) % 360.-180.))
            we = max(we, 1.55*abs(el[i]-mean_el))
    lo = np.array([az0-180., 2., .20, .20, 0.])
    hi = np.array([az0+180., 88., 180., 90., 1.])
    start = np.array([az0+(mean_az-az0+180.) % 360.-180., mean_el, wa, we, peak])
    initial = np.minimum(hi-1e-8, np.maximum(lo+1e-8, start))
    return fit(az, el, values, initial, lo, hi), peak, mass


@njit(cache=True, nogil=True)
def fit_batch(face, center, basis, xy, area, vertices, offsets, centers, ids, az, el, eps):
    """Fit a receiver's candidates without crossing the Python boundary per pair."""
    result = np.empty((len(ids), 7))
    for j in range(len(ids)):
        i = ids[j]
        caster = vertices[offsets[i]:offsets[i+1]]
        params, peak, mass = _pair(face, center, basis, xy, area, caster, centers[i]-center,
                                   az, el, eps)
        result[j, :5] = params
        result[j, 5], result[j, 6] = peak, mass
    return result
