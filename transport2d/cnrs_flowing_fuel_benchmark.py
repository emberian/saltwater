"""Tiberga et al. (2020), CNRS square cavity, SI internally except OpenMC.

Run with --help. The optional raw reference archive is Zenodo 3648639.
Arrays are indexed [y, x], with increasing y from the floor to the lid.
"""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tempfile
import zipfile

import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import factorized, spsolve


L = 2.0
VISCOSITY = 0.025
SCHMIDT = 2.0e8
PRANDTL = 3.075e5
RHO_CP = 6.15e6
EXPANSION = 2.0e-4
COOLING = 1.0e6
T_REF = 900.0
POWER = 1.0e9  # 1 m of out-of-plane depth
E_FISSION = 3.240722e-11

# Tables 3, A.16--23. Cross sections below in cm^-1, lengths in cm.
UPPER_MEV = np.array([20., 2.231, 0.4979, 0.02479, 0.005531, 0.0007485])
TOTAL = np.array([.165512, .217253, .318009, .242093, .250351, .272159])
FISSION = np.array([.00111309, .00108682, .00152219, .00258190, .00536326, .0144917])
NU = np.array([2.85517, 2.54532, 2.43328, 2.43127, 2.43330, 2.43330])
DIFFUSION = np.array([2.80064, 1.84021, 1.13110, 1.44786, 1.39750, 1.28252])
INV_SPEED = np.array([4.00367e-10, 7.39846e-10, 2.61748e-9, 6.69270e-9, 1.55845e-8, 4.24462e-8])
PROMPT = np.array([.353812, .523642, .121033, .00135457, .000151226, .00000737236])
DELAYED = np.array([.00430325, .387734, .581848, .0227947, .00289130, .000428935])
DECAY = np.array([.0124667, .0282917, .0425244, .133042, .292467, .666488, 1.63478, 3.55460])
BETA = np.array([.000233102, .00103262, .000681878, .00137726, .00214493, .000640917, .000605805, .000166016])

# Each row of each moment runs from incident group to outgoing group.
SCATTER = np.array([
    [[.108476, .0523316, .00401805, 1.09869e-4, 2.53290e-5, 3.78334e-6],
     [0, .183666, .0319138, 2.34218e-5, 2.25259e-6, 2.00405e-7],
     [0, 0, .298293, .0163470, 1.70575e-5, 1.24625e-6],
     [0, 0, 0, .217472, .0190243, 1.36858e-8],
     [0, 0, 0, 0, .227173, .0105885],
     [0, 0, 0, 0, 0, .237826]],
    [[.0502479, -.00531822, 4.77967e-4, 3.40533e-5, 8.93761e-6, 1.34789e-6],
     [0, .0378784, -.00677085, -1.92591e-6, -6.99121e-8, 1.59216e-8],
     [0, 0, .0242287, -.00513491, 8.27643e-7, 3.25237e-8],
     [0, 0, 0, .0175032, -.00564363, -5.05232e-10],
     [0, 0, 0, 0, .0149908, -.00322691],
     [0, 0, 0, 0, 0, .0117041]],
    [[.0292625, .00142924, 8.34387e-5, 1.81137e-5, 4.60830e-6, 7.72548e-7],
     [0, .0134479, -1.08011e-4, -1.22275e-7, -1.36245e-8, 5.37827e-9],
     [0, 0, .00326562, -2.07083e-4, 2.24708e-7, -5.79136e-8],
     [0, 0, 0, 7.74424e-4, -4.07402e-4, -2.06625e-9],
     [0, 0, 0, 0, 5.04809e-4, -1.82238e-4],
     [0, 0, 0, 0, 0, 3.21414e-4]],
    [[.0143002, -.00147138, 1.41136e-5, 4.86683e-6, 1.18151e-6, 1.98042e-7],
     [0, .00282616, -1.27263e-4, -2.35861e-8, 2.87008e-10, 7.05060e-9],
     [0, 0, 2.81143e-4, 1.40428e-4, 4.64989e-8, -6.27160e-8],
     [0, 0, 0, 1.23373e-5, -8.90726e-6, -3.97151e-10],
     [0, 0, 0, 0, 3.24220e-6, 6.27731e-7],
     [0, 0, 0, 0, 0, 8.75552e-6]]
])

CODES = ['CNRS-SP1', 'CNRS-SP3', 'PoliMi', 'PSI', 'TUD-S2', 'TUD-S6']
STATIC_PCM = np.array([411.3, 353.7, 421.2, 411.7, 482.6, 578.1])
DRIFT_PCM = np.array([-62.5, -62.6, -62., -63., -62., -60.7])
THERMAL_PCM = np.array([-1152., -1152.7, -1161., -1154.8, -1145.2, -1122.])
ARCHIVE_SHA256 = 'a6d109ebc216f58f059b7a801ebad19a4c6a4160c27b8a0266835442a1e90f50'


# Nine equally spaced values printed in Tables 5, 6, 9, and 11. CNRS for
# hydrodynamics, CNRS-SP1 for the coupled quantities. Kept independent of ZIP.
PRINTED_CNRS = {
    'Step01/ux_AA': [0, -.01924, -.05372, -.08369, -.1025, -.1043, -.07972, -.03080, 0],
    'Step01/uy_AA': [0, .07266, .08575, .06084, .01251, -.04789, -.09606, -.08722, 0],
    'Step01/ux_BB': [0, -.03517, -.06242, -.08720, -.1025, -.08766, -.01147, .1717, .5],
    'Step01/uy_BB': [0, 5.641e-5, 6.309e-4, .003862, .01251, .02524, .03048, .01500, 0],
    'Step02/fiss_dens_AA': [6.896e17, 7.436e18, 1.305e19, 1.678e19, 1.809e19,
                             1.678e19, 1.305e19, 7.436e18, 6.896e17],
    'Step11/DNP_AA': [1.335e16, 1.452e17, 2.212e17, 2.411e17, 2.268e17,
                       1.923e17, 1.461e17, 9.214e16, 1.316e16],
    'Step11/DNP_BB': [1.306e16, 1.190e17, 1.881e17, 2.193e17, 2.268e17,
                       2.261e17, 2.178e17, 1.754e17, 3.079e16],
    'Step12/T_AA': [928.0, 1195, 1341, 1349, 1298, 1225, 1136, 1041, 927.8],
    'Step12/T_BB': [928.1, 1148, 1272, 1301, 1298, 1304, 1307, 1253, 935.0],
    'Step12/delta_fiss_dens_AA': [7.800e16, 1.169e17, -5.694e17, -9.490e17,
                                   -7.979e17, -2.853e17, 2.626e17, 4.611e17, 7.776e16],
    'Step12/delta_fiss_dens_BB': [8.205e16, 2.640e17, -2.264e17, -6.431e17,
                                   -7.979e17, -7.557e17, -4.923e17, -3.953e16, 8.353e16],
}


def printed_comparison(name, samples):
    reference = PRINTED_CNRS[name]
    diff = np.asarray(samples)-reference
    return dict(relative_L2=np.linalg.norm(diff)/np.linalg.norm(reference),
                max_abs=np.max(abs(diff)))


def cavity(n, lid):
    """Steady streamfunction/vorticity on FV corners. Woods wall vorticity."""
    m = n + 1
    h = L / n
    psi = np.zeros(m*m)
    omega = np.zeros_like(psi)
    if lid:
        index = np.arange(m*m).reshape(m, m)
        interior = np.zeros((m, m))
        interior[1:-1, 1:-1] = 1
        inside = sp.diags(interior.ravel())
        boundary = sp.eye(m*m) - inside
        near_wall = sp.csr_matrix((m*m, m*m))
        for wall, near in [(index[0, 1:-1], index[1, 1:-1]),
                           (index[-1, 1:-1], index[-2, 1:-1]),
                           (index[1:-1, 0], index[1:-1, 1]),
                           (index[1:-1, -1], index[1:-1, -2])]:
            near_wall += sp.coo_matrix((np.ones(n-1), (wall, near)), shape=boundary.shape)
        edge = np.ones(m-1)
        d = sp.diags([-edge, edge], [-1, 1]) / (2*h)
        dx = inside @ sp.kron(sp.eye(m), d)
        dy = inside @ sp.kron(d, sp.eye(m))
        d2 = sp.diags([edge, -2*np.ones(m), edge], [-1, 0, 1]) / h**2
        lap = inside @ sp.kronsum(d2, d2)
        poisson = lap + boundary
        wall_psi = (3/h**2) * near_wall
        viscous = -VISCOSITY * lap + boundary + 0.5 * near_wall
        forcing = np.zeros(m*m)
        forcing[index[-1, 1:-1]] = -3*lid/h
        for _ in range(15):
            momentum = viscous + sp.diags(dy @ psi) @ dx - sp.diags(dx @ psi) @ dy
            residual = np.r_[poisson @ psi + inside @ omega,
                             momentum @ omega + wall_psi @ psi - forcing]
            if np.max(abs(residual)) < 2e-7:
                break
            momentum_psi = wall_psi + sp.diags(dx @ omega) @ dy - sp.diags(dy @ omega) @ dx
            jac = sp.bmat([[poisson, inside], [momentum_psi, momentum]], format='csc')
            change = spsolve(jac, -residual)
            psi += change[:m*m]
            omega += change[m*m:]
        else:
            raise RuntimeError('Steady cavity did not converge')
    psi = psi.reshape(m, m)
    # Shared face velocities are an exactly solenoidal discrete curl.
    return np.diff(psi, axis=0)/h, -np.diff(psi, axis=1)/h


def fv_operator(n, diffusivity, ux=None, uy=None, order=2, vacuum=False):
    """Divergence of advective and diffusive face currents on unit-depth cells."""
    h = L/n
    cells = np.arange(n*n).reshape(n, n)
    diffusion = np.broadcast_to(diffusivity, (n, n)).ravel()
    matrix = sp.csr_matrix((n*n, n*n))

    def add_flux(left, right, donor, coefficient):
        rows = np.r_[left, right]
        cols = np.tile(donor, 2)
        return sp.coo_matrix((np.r_[coefficient, -coefficient], (rows, cols)), shape=matrix.shape)

    for ids, velocity in [(cells, ux), (cells.T, None if uy is None else uy.T)]:
        left, right = ids[:, :-1].ravel(), ids[:, 1:].ravel()
        dl, dr = diffusion[left], diffusion[right]
        conductance = 2*dl*dr/(dl+dr)/h**2
        matrix += add_flux(left, right, left, conductance)
        matrix += add_flux(left, right, right, -conductance)
        if velocity is not None:
            speed = velocity[:, 1:-1].ravel()/h
            positive = speed >= 0
            upstream = np.where(positive, left, right)
            matrix += add_flux(left, right, upstream, speed)
            if order == 2:
                stride = ids[0, 1] - ids[0, 0]
                col = np.tile(np.arange(n-1), n)
                valid = np.where(positive, col > 0, col < n-2)
                far = upstream[valid] + np.where(positive[valid], -stride, stride)
                for donor, sign in [(upstream[valid], 1), (far, -1)]:
                    matrix += add_flux(left[valid], right[valid], donor, sign*speed[valid]/2)
        if vacuum:
            wall = ids[:, [0, -1]].ravel()
            d = diffusion[wall]
            # Zero incoming partial current: phi + 2D d(phi)/dn = 0.
            matrix += sp.coo_matrix((d/(h*(h/2 + 2*d)), (wall, wall)), shape=matrix.shape)
    return matrix.tocsc()


def precursor_response(n, ux, uy, order):
    transport = fv_operator(n, VISCOSITY/SCHMIDT, ux, uy, order)
    identity = sp.eye(n*n, format='csc')
    solves = [factorized(transport + rate*identity) for rate in DECAY]

    def emissions(birth):
        return np.array([b*rate*solve(birth) for b, rate, solve in zip(BETA, DECAY, solves)])
    return emissions


def group_solvers(n, density_ratio):
    ratio = np.broadcast_to(density_ratio, (n, n)).ravel()
    d = DIFFUSION[:, None]*.01/ratio
    sf = FISSION[:, None]*100*ratio
    loss = (TOTAL - SCATTER[0].diagonal())[:, None]*100*ratio
    solves = [factorized(fv_operator(n, dg.reshape(n, n), vacuum=True) + sp.diags(removal))
              for dg, removal in zip(d, loss)]
    return solves, ratio, d, sf


def eigenproblem(n, density_ratio, emissions, birth=None):
    """Power iteration on total nu-fission production with downscatter sweeps."""
    solves, ratio, d, sf = group_solvers(n, density_ratio)
    flux = np.zeros((6, n*n))
    if birth is None:
        birth = np.ones(n*n)
    birth = birth / birth.mean()
    for iteration in range(1, 301):
        delayed = emissions(birth).sum(axis=0)
        for g, solve in enumerate(solves):
            source = (1-BETA.sum())*PROMPT[g]*birth + DELAYED[g]*delayed
            source += (SCATTER[0, :g, g] @ flux[:g]) * (100*ratio)
            flux[g] = solve(source)
        rate = sf*flux
        new_birth = NU @ rate
        k = new_birth.mean()
        new_birth /= k
        residual = np.max(abs(new_birth-birth))
        birth = new_birth
        if residual < 1e-9:
            break
    else:
        raise RuntimeError('SP1 power iteration did not converge')
    scale = POWER / (E_FISSION * (L/n)**2 * rate.sum())
    rate *= scale
    birth = NU @ rate
    family = emissions(birth)
    balance = family.sum(axis=1)/(BETA*birth.sum())-1
    if np.max(abs(balance)) > 1e-8 or family.min() < 0:
        raise RuntimeError('Precursor conservation or positivity failed')
    return dict(k=k, fission=rate.sum(axis=0).reshape(n, n), rates=rate.reshape(6, n, n),
                birth=birth, delayed=family.sum(axis=0).reshape(n, n), balance=balance,
                iterations=iteration, shape_residual=residual, diffusion=d.reshape(6, n, n))


def importance_check(n, order):
    """Static left eigenfunction on the reduced six-group fission-source operator."""
    still = precursor_response(n, *cavity(n, 0.), order)
    moving = precursor_response(n, *cavity(n, .5), order)
    cold = eigenproblem(n, 1., still)
    flow = eigenproblem(n, 1., moving, cold['birth'])
    solves, _, _, sf = group_solvers(n, 1.)
    importance = np.ones(n*n)
    group = np.empty((6, n*n))
    # The homogeneous neutron loss blocks and the no-flow precursor blocks
    # are symmetric. Transpose the downscatter sweep by reversing its order.
    for _ in range(300):
        for g in reversed(range(6)):
            rhs = NU[g]*sf[g]*importance + 100*(SCATTER[0, g, g+1:] @ group[g+1:])
            group[g] = solves[g](rhs)
        delayed_weight = DELAYED @ group
        mapped = (1-BETA.sum())*(PROMPT @ group) + still(delayed_weight).sum(axis=0)
        left_k = mapped.mean()
        residual = np.max(abs(mapped/left_k - importance))
        if residual < 1e-10:
            break
        importance = mapped/left_k
    else:
        raise RuntimeError('Static importance did not converge')

    def predicted_change(birth):
        shift = (moving(birth) - still(birth)).sum(axis=0)
        dk = (delayed_weight @ shift)/(importance @ birth)
        return pcm(cold['k']+dk)-pcm(cold['k'])

    direct = pcm(flow['k'])-pcm(cold['k'])
    identity = predicted_change(flow['birth'])
    if abs(direct-identity) > 1e-4 or abs(left_k-cold['k']) > 1e-8:
        raise RuntimeError('Discrete left/right eigenvalue identity failed')
    return dict(cells_per_side=n, static_left_k=left_k, static_right_k=cold['k'],
                direct_delta_pcm=direct, adjoint_delta_pcm=identity,
                frozen_birth_adjoint_pcm=predicted_change(cold['birth']))


def thermal_feedback(n, ux, uy, emissions, cold, order):
    htc = COOLING/RHO_CP
    operator = fv_operator(n, VISCOSITY/PRANDTL, ux, uy, order)
    heat = factorized(operator + htc*sp.eye(n*n, format='csc'))
    state = cold
    rise = np.zeros(n*n)
    for it in range(1, 51):
        target = heat(state['fission'].ravel() * E_FISSION / RHO_CP)
        if np.max(abs(target-rise)) < 1e-6:
            break
        rise = target
        density = (1-EXPANSION*rise).reshape(n, n)
        state = eigenproblem(n, density, emissions, state['birth'])
    else:
        raise RuntimeError('Power/temperature iteration did not converge')
    return state, T_REF+rise.reshape(n, n), it


def centerline(a, axis, ends, x):
    """Average across the two central cells on even grids, then interpolate."""
    if axis == 'BB':
        a = a.T
    n = a.shape[0]
    line = (a[(n-1)//2, :] + a[n//2, :])/2
    coord = (np.arange(n)+.5)*L/n
    return np.interp(x, np.r_[0., coord, L], np.r_[ends[0], line, ends[1]])


def profile(a, axis, x):
    edge = a if axis == 'AA' else a.T
    mid = edge[[(len(edge)-1)//2, len(edge)//2]].mean(axis=0)
    return centerline(a, axis, mid[[0, -1]], x)


def fission_profile(state, axis, x):
    n = state['fission'].shape[0]
    # Reconstruct each group at the wall before forming the reaction-rate sum.
    d = state['diffusion']
    wall = (state['rates']*2*d/(2*d + L/(2*n))).sum(axis=0)
    ends = profile(wall, axis, [0, L])
    return centerline(state['fission'], axis, ends, x)


def velocity_profile(ux, uy, lid, component, axis, x):
    n = ux.shape[0]
    a = ux if component == 'ux' else uy
    if axis == 'BB':
        a = a.T
    node = np.linspace(0, L, n+1)
    mid = (node[1:]+node[:-1])/2
    coord = node if a.shape[1] == n+1 else mid
    line = (a[(a.shape[0]-1)//2] + a[a.shape[0]//2])/2
    if a.shape[1] == n:
        coord = np.r_[0, coord, L]
        line = np.r_[0, line, lid if component == 'ux' and axis == 'BB' else 0.]
    return np.interp(x, coord, line)


def pcm(k):
    return 1e5*(1-1/k)


def peak_xy(field):
    """Parabolic interpolation about the largest cell, independently per axis."""
    row, col = np.unravel_index(np.argmax(field), field.shape)
    def offset(v, i):
        if i == 0 or i == len(v)-1:
            return 0.
        return .5*(v[i-1]-v[i+1])/(v[i-1]-2*v[i]+v[i+1])
    return [(col+.5+offset(field[row], col))*L/len(field),
            (row+.5+offset(field[:, col], row))*L/len(field)]


def errors(value, references):
    diff = value-references
    return dict(zip(CODES, diff.tolist()))


class Profiles:
    def __init__(self, archive):
        self.values = {}
        self.archive = archive
        if archive and hashlib.sha256(archive.read_bytes()).hexdigest() != ARCHIVE_SHA256:
            raise ValueError('Expected the Zenodo 3648639 raw profile archive')

    def add(self, name, evaluate, reference=None):
        x = np.linspace(0, L, 201)
        calc = evaluate(x)
        result = {'every_0.25_m': calc[::25].tolist()}
        result['printed_CNRS_9_points'] = printed_comparison(reference or name, calc[::25])
        if self.archive:
            with zipfile.ZipFile(self.archive) as z:
                with z.open('CNRS_raw_results/'+(reference or name)) as f:
                    data = np.loadtxt(f, skiprows=1)
            if not np.allclose(x, data[:, 0]):
                raise ValueError('Unexpected reference coordinates')
            delta = calc[:, None]-data[:, 1:]
            codes = ['CNRS', 'PoliMi', 'PSI', 'TUD'] if data.shape[1] == 5 else CODES
            result['reference_profile'] = reference or name
            result['relative_L2'] = dict(zip(codes, np.linalg.norm(delta, axis=0)/
                                              np.linalg.norm(data[:, 1:], axis=0)))
            result['max_abs'] = dict(zip(codes, np.abs(delta).max(axis=0)))
        self.values[name] = result


def benchmark(n, lids, order, archive, thermal):
    profiles = Profiles(archive)
    ux, uy = cavity(n, 0.)
    # With motionless salt the small physical molecular diffusion still acts.
    static = eigenproblem(n, 1., precursor_response(n, ux, uy, order))
    rho0 = pcm(static['k'])
    for axis in ['AA', 'BB']:
        profiles.add('Step02/fiss_dens_'+axis, lambda x: fission_profile(static, axis, x),
                     'Step02/fiss_dens_AA')  # symmetry, only AA is published
    results = dict(cells_per_side=n, advection_order=order, static_k=static['k'],
                   static_rho_pcm=rho0, static_C_minus_reference_pcm=errors(rho0, STATIC_PCM),
                   static_peak_xy_m=peak_xy(static['delayed']), sweep=[])
    for lid in lids:
        state = static
        ux, uy = cavity(n, lid)
        if lid:
            emit = precursor_response(n, ux, uy, order)
            state = eigenproblem(n, 1., emit, static['birth'])
        change = pcm(state['k'])-rho0
        retained = state['delayed'].sum()/state['birth'].sum()
        flat = pcm(static['k']*(1-BETA.sum()+retained))-rho0
        results['sweep'].append(dict(lid_m_s=lid, Re=lid*L/VISCOSITY, k=state['k'],
            delta_rho_pcm=change, scalar_delta_pcm=flat, scalar_minus_coupled_pcm=flat-change,
            peak_xy_m=peak_xy(state['delayed']), max_family_balance_rel=max(abs(state['balance'])),
            max_div_u_per_s=np.max(abs(np.diff(ux, axis=1)+np.diff(uy, axis=0)))*n/L,
            shape_residual=state['shape_residual'], power_iterations=state['iterations']))
        if lid != .5:
            continue
        results['drift_C_minus_reference_pcm'] = errors(change, DRIFT_PCM)
        for axis in ['AA', 'BB']:
            for component in ['ux', 'uy']:
                profiles.add('Step01/'+component+'_'+axis,
                             lambda x: velocity_profile(ux, uy, lid, component, axis, x))
            profiles.add('Step11/DNP_'+axis, lambda x: profile(state['delayed'], axis, x))
        if thermal:
            hot, temp, it = thermal_feedback(n, ux, uy, emit, state, order)
            change = pcm(hot['k']) - pcm(state['k'])
            results['step12'] = dict(k=hot['k'], delta_rho_pcm=change, iterations=it,
                mean_T_K=temp.mean(), C_minus_reference_pcm=errors(change, THERMAL_PCM))
            for axis in ['AA', 'BB']:
                profiles.add('Step12/T_'+axis, lambda x: profile(temp, axis, x))
                profiles.add('Step12/delta_fiss_dens_'+axis,
                    lambda x: fission_profile(hot, axis, x)-fission_profile(static, axis, x))
    results['profiles'] = profiles.values
    return results


def ray_eigenvalue(ratio, seed, rays, inactive, active, threads):
    """OpenMC inner eigenproblem with one equivalent emission spectrum per FV cell."""
    import openmc
    openmc.reset_auto_ids()
    n = len(ratio)
    length = L*100
    groups = openmc.mgxs.EnergyGroups(np.r_[0, UPPER_MEV[::-1]*1e6])
    library = openmc.MGXSLibrary(groups)
    # Isotropic transport correction preserving group removal and absorption.
    transport = 1/(3*DIFFUSION)
    scatter = SCATTER[0] - np.diag(TOTAL-transport)
    absorption = TOTAL-SCATTER[0].sum(axis=1)
    universes = np.empty((n, n), dtype=object)
    materials = openmc.Materials()
    unique = {}
    for index in np.ndindex(ratio.shape):
        r = ratio[index]
        if r not in unique:
            spectrum = (1-BETA.sum())*PROMPT + r*DELAYED
            xs = openmc.XSdata('salt'+str(len(unique)), groups, temperatures=[T_REF])
            xs.order = 0
            xs.set_total(transport, T_REF)
            xs.set_absorption(absorption, T_REF)
            xs.set_scatter_matrix(scatter[:, :, None], T_REF)
            xs.set_fission(FISSION, T_REF)
            xs.set_nu_fission(NU*FISSION*spectrum.sum(), T_REF)
            xs.set_chi(spectrum/spectrum.sum(), T_REF)
            library.add_xsdata(xs)
            mat = openmc.Material()
            mat.add_macroscopic(xs.name)
            mat.set_density('macro', 1.0)
            materials.append(mat)
            unique[r] = mat
        universes[index] = openmc.Universe(cells=[openmc.Cell(fill=unique[r])])
    lattice = openmc.RectLattice()
    lattice.lower_left = (0., 0.)
    lattice.pitch = (length/n, length/n)
    lattice.universes = universes[::-1]  # lattice rows start at the top
    left, right = [openmc.XPlane(x0=x, boundary_type='vacuum') for x in [0., length]]
    bottom, top = [openmc.YPlane(y0=y, boundary_type='vacuum') for y in [0., length]]
    zlo, zhi = [openmc.ZPlane(z0=z, boundary_type='reflective') for z in [-1000., 1000.]]
    box = openmc.Cell(fill=lattice, region=+left & -right & +bottom & -top & +zlo & -zhi)
    geometry = openmc.Geometry([box])  # tall reflective z-prism avoids z-bounce chord splitting

    settings = openmc.Settings()
    settings.energy_mode = 'multi-group'
    settings.temperature = {'default': T_REF}
    settings.batches = inactive+active
    settings.inactive = inactive
    settings.particles = rays
    settings.seed = seed
    settings.output = {'summary': False, 'tallies': False}
    settings.random_ray = dict(distance_active=450., distance_inactive=0.,
        sample_method='halton', source_shape='linear_xy',
        ray_source=openmc.IndependentSource(space=openmc.stats.Box((0, 0, -1000.),
                                                                  (length, length, 1000.))))
    mesh = openmc.RegularMesh()
    mesh.dimension = (n, n)
    mesh.lower_left = (0., 0.)
    mesh.upper_right = (length, length)
    tally = openmc.Tally(name='group flux')
    tally.filters = [openmc.MeshFilter(mesh), openmc.EnergyFilter(groups.group_edges)]
    tally.scores = ['flux']
    model = openmc.Model(geometry, materials, settings, openmc.Tallies([tally]))
    executable = shutil.which('openmc') or Path(sys.executable).with_name('openmc')
    with tempfile.TemporaryDirectory(dir=Path.cwd(), prefix='cnrs_ray_') as tmp:
        mgfile = Path(tmp)/'mgxs.h5'
        library.export_to_hdf5(mgfile)
        materials.cross_sections = mgfile
        point = model.run(cwd=tmp, threads=threads, openmc_exec=executable, output=False)
        with openmc.StatePoint(point) as state:
            result = state.get_tally(name='group flux')
            # MeshFilter bins have x fastest; EnergyFilter bins are slow to fast.
            flux = result.mean.reshape(n, n, 6)[:, :, ::-1]
            rate = flux*FISSION
            scale = POWER/(rate.sum()*E_FISSION*(L/n)**2)
            birth = (rate @ NU)*scale
            k, stderr = state.keff.n, state.keff.s
    if not np.all(np.isfinite(birth)) or birth.min() <= 0:
        raise RuntimeError('OpenMC returned an invalid production tally')
    return k, stderr, birth


def ray_benchmark(n, seed, rays, inactive, active, threads, order):
    import openmc
    ux, uy = cavity(n, .5)
    emit = precursor_response(n, ux, uy, order)
    ratio = np.full((n, n), BETA.sum())
    history = []
    for outer in range(8):
        k, stderr, birth = ray_eigenvalue(ratio, seed, rays, inactive, active, threads)
        delayed = emit(birth.ravel()).sum(axis=0).reshape(n, n)
        target = delayed/birth
        # Fractional residual of the *delayed* contribution, weighted by production.
        residual = np.linalg.norm(delayed-ratio*birth)/np.linalg.norm(delayed)
        history.append(dict(k=k, reported_batch_se_k=stderr, delayed_relative_L2=residual))
        print(f'OpenMC seed {seed} pass {outer}: k={k:.8f}, delayed residual={residual:.3g}',
              flush=True)
        if outer and residual < 2e-4:
            break
        ratio = target
    else:
        raise RuntimeError('Random-ray precursor iteration did not converge on this quadrature')
    delta = pcm(k)-pcm(history[0]['k'])
    return dict(version=openmc.__version__, cells_per_side=n, seed=seed, rays_per_batch=rays,
                inactive=inactive, active=active, threads=threads, sample_method='halton',
                iterates=history, static_rho_pcm=pcm(history[0]['k']), delta_rho_pcm=delta,
                static_C_minus_reference_pcm=errors(pcm(history[0]['k']), STATIC_PCM),
                drift_C_minus_reference_pcm=errors(delta, DRIFT_PCM), peak_xy_m=peak_xy(delayed),
                balance_rel=delayed.sum()/(BETA.sum()*birth.sum())-1)


def report_header(archive):
    return {'paper_doi': '10.1016/j.anucene.2020.107428',
            'reference_doi': '10.5281/zenodo.3648639' if archive else None,
            'reference_zip_sha256': ARCHIVE_SHA256 if archive else None,
            'reference_pcm': {step: dict(zip(CODES, values)) for step, values in [
                ('static', STATIC_PCM), ('drift_minus_static', DRIFT_PCM),
                ('power_coupled_minus_drift', THERMAL_PCM)]},
            'units': {'fiss_dens': 'fissions m^-3 s^-1', 'DNP': 'neutrons m^-3 s^-1',
                      'ux': 'm/s', 'uy': 'm/s', 'T': 'K', 'relative_L2': 'fraction',
                      'max_abs': 'profile units'},
            'sp1': []}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cells', type=int, nargs='*', default=[64, 96])
    parser.add_argument('--endpoint-cells', type=int, default=0,
                        help='refine only the static and 0.5 m/s endpoints and their profiles')
    parser.add_argument('--lids', type=float, nargs='+', default=[0., .1, .2, .3, .4, .5])
    parser.add_argument('--order', type=int, choices=[1, 2], default=2)
    parser.add_argument('--reference-zip', type=Path)
    parser.add_argument('--no-thermal', action='store_true')
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--ray-cells', type=int, default=0, help='enable the coupled OpenMC check')
    parser.add_argument('--importance-cells', type=int, default=0,
                        help='verify the exact static-adjoint eigenvalue perturbation identity')
    parser.add_argument('--seeds', type=int, nargs='+', default=[17, 739])
    parser.add_argument('--rays', type=int, default=600)
    parser.add_argument('--inactive', type=int, default=350)
    parser.add_argument('--active', type=int, default=150)
    parser.add_argument('--threads', type=int, default=3)
    args = parser.parse_args()
    extra_grids = (args.ray_cells, args.importance_cells, args.endpoint_cells)
    grids = [*args.cells, *(n for n in extra_grids if n)]
    if not grids or min(grids) < 6 or any(not 0 <= v <= .5 for v in args.lids):
        parser.error('Use at least one grid, six cells per side, and lid speeds from 0 to 0.5 m/s')
    if args.ray_cells and min(args.threads, args.rays, args.inactive, args.active-1, *args.seeds) < 1:
        parser.error('Ray counts, seed and threads must be positive with at least two active batches')
    results = report_header(args.reference_zip)
    for n in args.cells:
        print(f'Solving SP1 on {n} x {n}', flush=True)
        results['sp1'].append(benchmark(n, args.lids, args.order, args.reference_zip,
                                       not args.no_thermal))
    if args.endpoint_cells:
        results['endpoint_refinement'] = benchmark(args.endpoint_cells, [0., .5], args.order,
                                                   args.reference_zip, not args.no_thermal)
    if args.importance_cells:
        results['importance'] = importance_check(args.importance_cells, args.order)
    if args.ray_cells:
        results['random_ray'] = [ray_benchmark(args.ray_cells, seed, args.rays, args.inactive,
                                   args.active, args.threads, args.order) for seed in args.seeds]
    args.output.write_text(json.dumps(results, indent=1, allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
