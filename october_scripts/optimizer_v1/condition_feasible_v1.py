"""Find coefficient vectors satisfying AO overlap condition ceilings.

This preliminary stage uses only overlap matrices, so it is much cheaper
than repeated Kohn-Sham diagonalization and works from an infeasible seed.
"""
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize


def condition_and_gradient(case, x):
    """Return worst log(condition) over k and its analytic derivative."""
    s = case['s']
    if s.ndim == 2:
        s = s[None]
    t = case['t0'] + np.tensordot(x, case['dt'], axes=1)
    dt = case['dt']
    values = []
    gradients = []
    for sk in s:
        st = sk @ t
        sm = t.T @ st
        sm = (sm + sm.conj().T) * .5
        diag = np.real(np.diag(sm))
        if np.any(diag <= 0):
            raise ValueError('Nonpositive AO norm in condition search')
        scale = 1 / np.sqrt(diag)
        a = scale[:, None] * sm * scale[None, :]
        ev, vec = eigh(a, check_finite=False, subset_by_index=[0, len(a)-1])
        if ev[0] <= 0:
            raise ValueError('Nonpositive overlap eigenvalue in condition search')
        lo, hi = ev[0], ev[-1]
        u, v = vec[:, 0], vec[:, -1]
        grad = np.empty(len(x))
        for p, deriv in enumerate(dt):
            dsm = deriv.T @ st + t.T @ (sk @ deriv)
            dsm = (dsm + dsm.conj().T) * .5
            dd = np.real(np.diag(dsm)) / diag
            da = scale[:, None] * dsm * scale[None, :]
            da -= .5 * (dd[:, None] + dd[None, :]) * a
            grad[p] = np.real(np.vdot(v, da @ v)) / hi - np.real(np.vdot(u, da @ u)) / lo
        values.append(float(np.log(hi / lo)))
        gradients.append(grad)
    i = int(np.argmax(values))
    return values[i], gradients[i]


def find_feasible(cases, x0, limit, margin=0.05, maxiter=300):
    """Minimize squared excess log condition; return verified feasible vector."""
    ceiling = np.log(limit) - margin

    def objective(x):
        individual = [condition_and_gradient(c, x) for c in cases]
        excess = np.array([max(0., v - ceiling) for v, _ in individual])
        loss = float(np.dot(excess, excess))
        grad = sum((2 * e * g for e, (_, g) in zip(excess, individual)),
                   np.zeros_like(x))
        return loss, grad

    if objective(x0)[0] == 0:
        return x0.copy(), {'success': True, 'iterations': 0, 'loss': 0.}
    result = minimize(objective, x0, jac=True, method='L-BFGS-B',
                      bounds=[(-3., 3.)] * len(x0),
                      options={'maxiter': maxiter, 'ftol': 1e-12, 'gtol': 1e-8})
    final = objective(result.x)[0]
    return result.x, {'success': final == 0., 'iterations': int(result.nit),
                      'loss': final, 'message': str(result.message)}
