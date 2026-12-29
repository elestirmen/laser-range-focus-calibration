"""LRF terimi açılıp kapanabilen demet dengeleme (Levenberg-Marquardt + Schur tümleyeni).

Bilinmeyenler
  kamera i : dönme R_i (dünya ENU -> kamera, sol pertürbasyon), merkez C_i
  ortak    : f, cx, cy, k1, k2, k3, p1, p2  (+ LRF a, b)
  nokta p  : X_p (ENU)
Gözlemler
  yeniden izdüşüm (Brown-Conrady / OpenCV modeli), GNSS kamera konumu önseli,
  LRF: görüntü merkezine yakın noktaların kamera derinliği = a + (1+b)*r_i
"""
import numpy as np
import scipy.sparse as sp
from scipy.linalg import cho_factor, cho_solve

INTR = ['f', 'cx', 'cy', 'k1', 'k2', 'k3', 'p1', 'p2']


def rodrigues(w):
    th = np.linalg.norm(w, axis=1)[:, None, None]
    K = np.zeros((len(w), 3, 3))
    K[:, 0, 1], K[:, 0, 2], K[:, 1, 2] = -w[:, 2], w[:, 1], -w[:, 0]
    K = K - K.transpose(0, 2, 1)
    th_s = np.where(th < 1e-12, 1.0, th)
    A = np.where(th < 1e-12, 1.0, np.sin(th_s) / th_s)
    B = np.where(th < 1e-12, 0.5, (1 - np.cos(th_s)) / th_s ** 2)
    return np.eye(3)[None] + A * K + B * K @ K


def project(intr, Xc):
    f, cx, cy, k1, k2, k3, p1, p2 = intr
    x = Xc[:, 0] / Xc[:, 2]; y = Xc[:, 1] / Xc[:, 2]
    r2 = x * x + y * y
    rad = 1 + k1 * r2 + k2 * r2 ** 2 + k3 * r2 ** 3
    xd = x * rad + 2 * p1 * x * y + p2 * (r2 + 2 * x * x)
    yd = y * rad + p1 * (r2 + 2 * y * y) + 2 * p2 * x * y
    return f * xd + cx, f * yd + cy, (x, y, r2, rad, xd, yd)


class BA:
    def __init__(self, R, C, X, intr, cam, pt, u, v, C_gnss, sig_gnss,
                 sig_px=0.7, lrf=None, free_intr=None, free_lrf=(False, False), huber=2.0):
        self.R = R.copy(); self.C = C.copy(); self.X = X.copy()
        self.intr = np.array(intr, float)
        self.lrf_ab = np.zeros(2)
        self.cam, self.pt, self.u, self.v = cam, pt, u, v
        self.Cg, self.sg = C_gnss, sig_gnss          # (Nc,3), (Nc,3)
        self.spx = sig_px; self.huber = huber
        self.lrf = lrf                               # dict: cam, pt, r, sig (her kayıt bir nokta-derinlik gözlemi)
        self.Nc, self.Np = len(C), len(X)
        self.free_intr = np.array(free_intr if free_intr is not None else [True] * 8)
        self.free_lrf = np.array(free_lrf)
        self.gidx = np.r_[np.where(self.free_intr)[0], 8 + np.where(self.free_lrf)[0]]  # serbest ortak param.
        self.G = len(self.gidx)
        self.wobs = np.ones(len(cam))

    # ---------- artıklar ve Jacobian ----------
    def residuals(self, R=None, C=None, X=None, intr=None, ab=None):
        R = self.R if R is None else R; C = self.C if C is None else C
        X = self.X if X is None else X; intr = self.intr if intr is None else intr
        ab = self.lrf_ab if ab is None else ab
        Xc = np.einsum('nij,nj->ni', R[self.cam], X[self.pt] - C[self.cam])
        uu, vv, _ = project(intr, Xc)
        rp = np.c_[uu - self.u, vv - self.v] / self.spx
        rg = (C - self.Cg) / self.sg
        out = dict(rp=rp, rg=rg)
        if self.lrf is not None:
            L = self.lrf
            d = np.einsum('nj,nj->n', R[L['cam'], 2, :], X[L['pt']] - C[L['cam']])
            out['rl'] = (d - (ab[0] + (1 + ab[1]) * L['r'])) / L['sig']
        return out

    def cost(self, res):
        # Huber ağırlıklı maliyet (yeniden izdüşüm), karesel (diğerleri)
        a = np.linalg.norm(res['rp'], axis=1)
        h = self.huber
        c = np.where(a <= h, a ** 2, 2 * h * a - h * h) * self.wobs
        tot = c.sum() + (res['rg'] ** 2).sum()
        if 'rl' in res:
            b = np.abs(res['rl']); hl = 3.0
            tot += np.where(b <= hl, b ** 2, 2 * hl * b - hl * hl).sum()
        return tot

    def build(self):
        """Ağırlıklı J ve r; sütun düzeni: [kamera 6Nc | ortak G | noktalar 3Np]"""
        Nc, Np, G = self.Nc, self.Np, self.G
        cam, pt = self.cam, self.pt
        R, C, X = self.R, self.C, self.X
        f, cx, cy, k1, k2, k3, p1, p2 = self.intr
        Xc = np.einsum('nij,nj->ni', R[cam], X[pt] - C[cam])
        uu, vv, (x, y, r2, rad, xd, yd) = project(self.intr, Xc)
        r = np.c_[uu - self.u, vv - self.v] / self.spx
        # Huber IRLS ağırlığı
        a = np.linalg.norm(r, axis=1)
        w = np.where(a <= self.huber, 1.0, np.sqrt(self.huber / np.maximum(a, 1e-9))) * np.sqrt(self.wobs)
        drad = k1 + 2 * k2 * r2 + 3 * k3 * r2 ** 2
        dxd_dx = rad + 2 * x * x * drad + 2 * p1 * y + 6 * p2 * x
        dxd_dy = 2 * x * y * drad + 2 * p1 * x + 2 * p2 * y
        dyd_dx = 2 * x * y * drad + 2 * p1 * x + 2 * p2 * y
        dyd_dy = rad + 2 * y * y * drad + 6 * p1 * y + 2 * p2 * x
        D = np.zeros((len(cam), 2, 2))
        D[:, 0, 0] = f * dxd_dx; D[:, 0, 1] = f * dxd_dy; D[:, 1, 0] = f * dyd_dx; D[:, 1, 1] = f * dyd_dy
        iz = 1 / Xc[:, 2]
        Pj = np.zeros((len(cam), 2, 3))
        Pj[:, 0, 0] = iz; Pj[:, 0, 2] = -Xc[:, 0] * iz * iz
        Pj[:, 1, 1] = iz; Pj[:, 1, 2] = -Xc[:, 1] * iz * iz
        DP = D @ Pj                                    # d(uv)/d(Xc)  (n,2,3)
        Xx, Xy, Xz = Xc.T
        Sk = np.zeros((len(cam), 3, 3))                # dXc/dw = -[Xc]x
        Sk[:, 0, 1] = Xz; Sk[:, 0, 2] = -Xy; Sk[:, 1, 0] = -Xz; Sk[:, 1, 2] = Xx; Sk[:, 2, 0] = Xy; Sk[:, 2, 1] = -Xx
        Jw = DP @ Sk
        JC = -DP @ R[cam]
        JX = DP @ R[cam]
        Ji = np.zeros((len(cam), 2, 8))
        Ji[:, 0, 0] = xd; Ji[:, 1, 0] = yd
        Ji[:, 0, 1] = 1; Ji[:, 1, 2] = 1
        Ji[:, 0, 3] = f * x * r2; Ji[:, 1, 3] = f * y * r2
        Ji[:, 0, 4] = f * x * r2 ** 2; Ji[:, 1, 4] = f * y * r2 ** 2
        Ji[:, 0, 5] = f * x * r2 ** 3; Ji[:, 1, 5] = f * y * r2 ** 3
        Ji[:, 0, 6] = f * 2 * x * y; Ji[:, 1, 6] = f * (r2 + 2 * y * y)
        Ji[:, 0, 7] = f * (r2 + 2 * x * x); Ji[:, 1, 7] = f * 2 * x * y
        Ji = Ji[:, :, self.free_intr] if True else Ji
        sc = (w / self.spx)[:, None, None]
        Jw, JC, JX, Ji = Jw * sc, JC * sc, JX * sc, Ji * sc
        r = r * w[:, None]
        n = len(cam); rows = np.arange(2 * n).reshape(n, 2)
        Gi = Ji.shape[2]
        cols_c = 6 * cam[:, None] + np.arange(6)[None]                     # (n,6)
        cols_g = 6 * Nc + np.arange(Gi)[None].repeat(n, 0)                  # (n,Gi)
        cols_p = 6 * Nc + G + 3 * pt[:, None] + np.arange(3)[None]          # (n,3)
        vals = np.concatenate([np.concatenate([Jw, JC], 2), Ji, JX], 2)     # (n,2,6+Gi+3)
        cols = np.concatenate([cols_c, cols_g, cols_p], 1)                  # (n,6+Gi+3)
        RR = [rows[:, :, None].repeat(cols.shape[1], 2).ravel()]
        CC = [np.repeat(cols[:, None, :], 2, 1).ravel()]
        VV = [vals.ravel()]
        res = [r.ravel()]
        nr = 2 * n
        # GNSS önselleri
        rg = ((C - self.Cg) / self.sg).ravel()
        RR.append(nr + np.arange(3 * Nc)); CC.append((6 * np.arange(Nc)[:, None] + 3 + np.arange(3)).ravel())
        VV.append((1 / self.sg).ravel()); res.append(rg); nr += 3 * Nc
        # LRF
        if self.lrf is not None:
            L = self.lrf; m = len(L['cam'])
            Rz = R[L['cam'], 2, :]
            dX = X[L['pt']] - C[L['cam']]
            d = np.einsum('nj,nj->n', Rz, dX)
            Xcl = np.einsum('nij,nj->ni', R[L['cam']], dX)
            rl = (d - (self.lrf_ab[0] + (1 + self.lrf_ab[1]) * L['r'])) / L['sig']
            wl = np.where(np.abs(rl) <= 3.0, 1.0, np.sqrt(3.0 / np.abs(rl)))
            s = wl / L['sig']
            jw = np.c_[Xcl[:, 1], -Xcl[:, 0], np.zeros(m)] * s[:, None]
            jc = -Rz * s[:, None]; jx = Rz * s[:, None]
            rws = nr + np.arange(m)
            parts_c = [(6 * L['cam'][:, None] + np.arange(3)[None], jw), (6 * L['cam'][:, None] + 3 + np.arange(3)[None], jc),
                       (6 * Nc + G + 3 * L['pt'][:, None] + np.arange(3)[None], jx)]
            for cl, vl in parts_c:
                RR.append(np.repeat(rws, 3)); CC.append(cl.ravel()); VV.append(vl.ravel())
            for q in range(2):
                if self.free_lrf[q]:
                    gcol = 6 * Nc + Gi + int(self.free_lrf[:q].sum())
                    RR.append(rws); CC.append(np.full(m, gcol)); VV.append(-(1.0 if q == 0 else L['r']) * s)
            res.append(rl * wl); nr += m
        Jm = sp.csr_matrix((np.concatenate(VV), (np.concatenate(RR), np.concatenate(CC))),
                           shape=(nr, 6 * Nc + G + 3 * Np))
        return Jm, np.concatenate(res)

    # ---------- LM adımı ----------
    def solve_step(self, H, g, lam):
        nR = 6 * self.Nc + self.G
        H = H.tocsr()
        HRR = H[:nR, :nR].toarray(); HRP = H[:nR, nR:]; HPP = H[nR:, nR:]
        gR, gP = g[:nR], g[nR:]
        # nokta blokları
        Np = self.Np
        Hb = np.zeros((Np, 3, 3))
        coo = HPP.tocoo()
        Hb[coo.row // 3, coo.row % 3, coo.col % 3] += np.where(coo.row // 3 == coo.col // 3, coo.data, 0)
        dR = np.diagonal(HRR).copy(); dP = np.einsum('nii->ni', Hb).copy()
        HRR[np.diag_indices(nR)] += lam * np.maximum(dR, 1e-9)
        Hb[:, [0, 1, 2], [0, 1, 2]] += lam * np.maximum(dP, 1e-9)
        nact = np.bincount(self.pt[self.wobs > 0], minlength=Np)
        Hb[nact < 2] += 1e6 * np.eye(3)          # gözlemi kalmayan noktaları sabitle
        Hbi = np.linalg.inv(Hb)
        idx = np.arange(3 * Np).reshape(Np, 3)
        Binv = sp.csr_matrix((Hbi.ravel(), (np.repeat(idx, 3, 1).ravel(), np.tile(idx, (1, 3)).ravel())), shape=(3 * Np, 3 * Np))
        T = (HRP @ Binv)
        # bellek: Schur tümleyeni yerinde (yoğun geçici matris oluşturmadan)
        TT = (T @ HRP.T).tocoo(); TT.sum_duplicates()
        HRR[TT.row, TT.col] -= TT.data
        del TT
        S = HRR
        rhs = gR - T @ gP
        cf = cho_factor(S, lower=False, check_finite=False, overwrite_a=True)
        xR = cho_solve(cf, rhs, check_finite=False)
        xP = Binv @ (gP - HRP.T @ xR)
        return xR, xP, (cf, T, Binv, HRP)

    def apply(self, xR, xP):
        Nc = self.Nc
        dc = xR[:6 * Nc].reshape(Nc, 6)
        R = rodrigues(dc[:, :3]) @ self.R
        C = self.C + dc[:, 3:]
        intr = self.intr.copy(); ab = self.lrf_ab.copy()
        gi = xR[6 * Nc:]
        k = 0
        for q in range(8):
            if self.free_intr[q]:
                intr[q] += gi[k]; k += 1
        for q in range(2):
            if self.free_lrf[q]:
                ab[q] += gi[k]; k += 1
        X = self.X + xP.reshape(-1, 3)
        return R, C, X, intr, ab

    def run(self, iters=30, lam=1e-4, tol=1e-7, verbose=True, outlier_px=None):
        c0 = self.cost(self.residuals())
        for it in range(iters):
            J, r = self.build()
            H = (J.T @ J).tocsr(); g = -(J.T @ r)
            for _ in range(10):
                xR, xP, _ = self.solve_step(H, g, lam)
                R, C, X, intr, ab = self.apply(xR, xP)
                c1 = self.cost(self.residuals(R, C, X, intr, ab))
                if c1 < c0:
                    self.R, self.C, self.X, self.intr, self.lrf_ab = R, C, X, intr, ab
                    rel = (c0 - c1) / c0; c0 = c1; lam = max(lam / 3, 1e-9)
                    break
                lam *= 5
            else:
                rel = 0
            if verbose:
                rp = self.residuals()['rp'] * self.spx
                print(f'it {it:2d} maliyet {c0:.4e} lam {lam:.1e} reproj_medyan {np.median(np.linalg.norm(rp,axis=1)):.3f}px f {self.intr[0]:.2f} ab {self.lrf_ab.round(4)}', flush=True)
            if outlier_px is not None and it in (4, 9):
                e = np.linalg.norm(self.residuals()['rp'] * self.spx, axis=1)
                self.wobs = (e < outlier_px).astype(float)
                c0 = self.cost(self.residuals())
            if rel < tol and it > 10:
                break
        return self

    def covariance_R(self, lam=0.0):
        """Kamera+ortak parametrelerin kovaryansı (a posteriori varyans faktörüyle).
        lam: normal matrisin köşegenine bağıl sönümleme. İlk bloklar (Ürgüp, Karlık Dağ, Mustafapaşa, TERCOM)
        lam = 0 ile, Damsa blokları lam = 1e-9 ile çözüldü (damsa_*/calistir_dm.py); çözümün kendisini etkilemez."""
        J, r = self.build()
        H = (J.T @ J).tocsr(); g = -(J.T @ r)
        xR, xP, (cf, T, Binv, HRP) = self.solve_step(H, g, lam)
        nR = 6 * self.Nc + self.G
        dof = len(r) - J.shape[1]
        s02 = (r ** 2).sum() / dof
        # yalnızca ortak blok + istenirse kamera Z
        E = np.zeros((nR, self.G)); E[6 * self.Nc + np.arange(self.G), np.arange(self.G)] = 1
        Cg = cho_solve(cf, E, check_finite=False)[6 * self.Nc:] * s02
        return Cg, s02, cf
