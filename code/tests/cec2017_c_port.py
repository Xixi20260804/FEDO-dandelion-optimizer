"""Literal, scalar, line-by-line Python transliteration of the official cec17_test_func.cpp
(C version, N. H. Awad, last update 29 Jun 2017; copy in tests/data/cec2017_official/).

Purpose: an independent oracle for fedo/cec2017.py. It deliberately shares NO code with the
vectorised module: it has its own fscanf-style loader and emulates C pointer semantics, i.e.
the global work buffers ``y`` and ``z`` (length nx) and pointer offsets such as &y[G[i]],
&Os[i*nx], &Mr[i*nx*nx], &SS[i*nx]. Python lists are mutated in place exactly as the C arrays
are, so aliasing effects (e.g. bi_rastrigin writing y while reading x = &y[G[2]], or
schaffer_F7 reading the global y) are reproduced. Uninitialised C memory is emulated by NaN,
so any read of it would propagate NaN and fail the tests.

Slow by design (pure Python, math module = C libm semantics). Use only for testing.
"""
import math

INF = 1.0e99
EPS = 1.0e-14
E = 2.7182818284590452353602874713526625
PI = 3.1415926535897932384626433832795029
NAN = float("nan")


class _Stream:
    """Minimal fscanf emulation over a text file: %lf / %d tokens and %*[^\n]%*c."""

    def __init__(self, path):
        with open(path, "r") as fh:
            self.s = fh.read()
        self.p = 0

    def _skip_ws(self):
        s, p = self.s, self.p
        while p < len(s) and s[p] in " \t\r\n\f\v":
            p += 1
        self.p = p

    def read(self, conv):
        self._skip_ws()
        s, p = self.s, self.p
        if p >= len(s):
            return None  # EOF: target left unassigned (uninitialised in C)
        q = p
        while q < len(s) and s[q] not in " \t\r\n\f\v":
            q += 1
        self.p = q
        return conv(s[p:q])

    def skip_line(self):  # fscanf(fpt, "%*[^\n]%*c")
        s, p = self.s, self.p
        while p < len(s) and s[p] != "\n":
            p += 1
        if p < len(s):
            p += 1
        self.p = p


class CEC17:
    def __init__(self, data_dir, func_num, nx):
        cf_num = 10
        self.nx, self.func_num = nx, func_num
        self.y = [NAN] * nx
        self.z = [NAN] * nx
        # --- Load Matrix M ---
        st = _Stream(f"{data_dir}/M_{func_num}_D{nx}.txt")
        n_m = nx * nx if func_num < 20 else cf_num * nx * nx
        self.M = [NAN] * n_m
        for i in range(n_m):
            v = st.read(float)
            if v is None:
                break
            self.M[i] = v
        # --- Load shift_data ---
        st = _Stream(f"{data_dir}/shift_data_{func_num}.txt")
        if func_num < 20:
            self.OShift = [NAN] * nx
            for i in range(nx):
                v = st.read(float)
                if v is not None:
                    self.OShift[i] = v
        else:
            self.OShift = [NAN] * (nx * cf_num)
            for i in range(cf_num - 1):
                for j in range(nx):
                    v = st.read(float)
                    if v is not None:
                        self.OShift[i * nx + j] = v
                st.skip_line()
            for j in range(nx):
                v = st.read(float)
                if v is not None:
                    self.OShift[(cf_num - 1) * nx + j] = v
        # --- Load Shuffle_data ---
        self.SS = None
        if 11 <= func_num <= 20:
            st = _Stream(f"{data_dir}/shuffle_data_{func_num}_D{nx}.txt")
            self.SS = [st.read(int) for _ in range(nx)]
        elif func_num in (29, 30):
            st = _Stream(f"{data_dir}/shuffle_data_{func_num}_D{nx}.txt")
            self.SS = [st.read(int) for _ in range(nx * cf_num)]

    # ------------------------------------------------------------------ helpers
    def shiftfunc(self, x, xo, xshift, nx, Os, oo):
        for i in range(nx):
            xshift[i] = x[xo + i] - Os[oo + i]

    def rotatefunc(self, x, xrot, nx, Mr, mo):
        for i in range(nx):
            xrot[i] = 0
            for j in range(nx):
                xrot[i] = xrot[i] + x[j] * Mr[mo + i * nx + j]

    def sr_func(self, x, xo, nx, Os, oo, Mr, mo, sh_rate, s_flag, r_flag):
        y, sr_x = self.y, self.z  # every call site in the C code passes z as sr_x
        if s_flag == 1:
            if r_flag == 1:
                self.shiftfunc(x, xo, y, nx, Os, oo)
                for i in range(nx):
                    y[i] = y[i] * sh_rate
                self.rotatefunc(y, sr_x, nx, Mr, mo)
            else:
                self.shiftfunc(x, xo, sr_x, nx, Os, oo)
                for i in range(nx):
                    sr_x[i] = sr_x[i] * sh_rate
        else:
            if r_flag == 1:
                for i in range(nx):
                    y[i] = x[xo + i] * sh_rate
                self.rotatefunc(y, sr_x, nx, Mr, mo)
            else:
                for i in range(nx):
                    sr_x[i] = x[xo + i] * sh_rate

    # ------------------------------------------------------------------ basic functions
    def ellips_func(self, x, xo, nx, Os, oo, Mr, mo, s_flag, r_flag):
        z = self.z
        f = 0.0
        self.sr_func(x, xo, nx, Os, oo, Mr, mo, 1.0, s_flag, r_flag)
        for i in range(nx):
            f += math.pow(10.0, 6.0 * i / (nx - 1)) * z[i] * z[i]
        return f

    def zakharov_func(self, x, xo, nx, Os, oo, Mr, mo, s_flag, r_flag):
        z = self.z
        self.sr_func(x, xo, nx, Os, oo, Mr, mo, 1.0, s_flag, r_flag)
        sum1 = 0.0
        sum2 = 0.0
        for i in range(nx):
            xi = z[i]
            sum1 = sum1 + math.pow(xi, 2)
            sum2 = sum2 + 0.5 * (i + 1) * xi
        return sum1 + math.pow(sum2, 2) + math.pow(sum2, 4)

    def levy_func(self, x, xo, nx, Os, oo, Mr, mo, s_flag, r_flag):
        z = self.z
        self.sr_func(x, xo, nx, Os, oo, Mr, mo, 1.0, s_flag, r_flag)
        w = [1.0 + (z[i] - 1.0) / 4.0 for i in range(nx)]
        term1 = math.pow(math.sin(PI * w[0]), 2)
        term3 = math.pow(w[nx - 1] - 1, 2) * (1 + math.pow(math.sin(2 * PI * w[nx - 1]), 2))
        s = 0.0
        for i in range(nx - 1):
            wi = w[i]
            s = s + math.pow(wi - 1, 2) * (1 + 10 * math.pow(math.sin(PI * wi + 1), 2))
        return term1 + s + term3

    def bent_cigar_func(self, x, xo, nx, Os, oo, Mr, mo, s_flag, r_flag):
        z = self.z
        self.sr_func(x, xo, nx, Os, oo, Mr, mo, 1.0, s_flag, r_flag)
        f = z[0] * z[0]
        for i in range(1, nx):
            f += math.pow(10.0, 6.0) * z[i] * z[i]
        return f

    def discus_func(self, x, xo, nx, Os, oo, Mr, mo, s_flag, r_flag):
        z = self.z
        self.sr_func(x, xo, nx, Os, oo, Mr, mo, 1.0, s_flag, r_flag)
        f = math.pow(10.0, 6.0) * z[0] * z[0]
        for i in range(1, nx):
            f += z[i] * z[i]
        return f

    def rosenbrock_func(self, x, xo, nx, Os, oo, Mr, mo, s_flag, r_flag):
        z = self.z
        f = 0.0
        self.sr_func(x, xo, nx, Os, oo, Mr, mo, 2.048 / 100.0, s_flag, r_flag)
        z[0] += 1.0
        for i in range(nx - 1):
            z[i + 1] += 1.0
            tmp1 = z[i] * z[i] - z[i + 1]
            tmp2 = z[i] - 1.0
            f += 100.0 * tmp1 * tmp1 + tmp2 * tmp2
        return f

    def schaffer_F7_func(self, x, xo, nx, Os, oo, Mr, mo, s_flag, r_flag):
        y, z = self.y, self.z
        f = 0.0
        self.sr_func(x, xo, nx, Os, oo, Mr, mo, 1.0, s_flag, r_flag)
        for i in range(nx - 1):
            z[i] = math.pow(y[i] * y[i] + y[i + 1] * y[i + 1], 0.5)
            tmp = math.sin(50.0 * math.pow(z[i], 0.2))
            f += math.pow(z[i], 0.5) + math.pow(z[i], 0.5) * tmp * tmp
        return f * f / (nx - 1) / (nx - 1)

    def ackley_func(self, x, xo, nx, Os, oo, Mr, mo, s_flag, r_flag):
        z = self.z
        sum1 = 0.0
        sum2 = 0.0
        self.sr_func(x, xo, nx, Os, oo, Mr, mo, 1.0, s_flag, r_flag)
        for i in range(nx):
            sum1 += z[i] * z[i]
            sum2 += math.cos(2.0 * PI * z[i])
        sum1 = -0.2 * math.sqrt(sum1 / nx)
        sum2 /= nx
        return E - 20.0 * math.exp(sum1) - math.exp(sum2) + 20.0

    def weierstrass_func(self, x, xo, nx, Os, oo, Mr, mo, s_flag, r_flag):
        z = self.z
        a, b, k_max = 0.5, 3.0, 20
        f = 0.0
        self.sr_func(x, xo, nx, Os, oo, Mr, mo, 0.5 / 100.0, s_flag, r_flag)
        sum2 = 0.0
        for i in range(nx):
            s = 0.0
            sum2 = 0.0
            for j in range(k_max + 1):
                s += math.pow(a, j) * math.cos(2.0 * PI * math.pow(b, j) * (z[i] + 0.5))
                sum2 += math.pow(a, j) * math.cos(2.0 * PI * math.pow(b, j) * 0.5)
            f += s
        f -= nx * sum2
        return f

    def griewank_func(self, x, xo, nx, Os, oo, Mr, mo, s_flag, r_flag):
        z = self.z
        s, p = 0.0, 1.0
        self.sr_func(x, xo, nx, Os, oo, Mr, mo, 600.0 / 100.0, s_flag, r_flag)
        for i in range(nx):
            s += z[i] * z[i]
            p *= math.cos(z[i] / math.sqrt(1.0 + i))
        return 1.0 + s / 4000.0 - p

    def rastrigin_func(self, x, xo, nx, Os, oo, Mr, mo, s_flag, r_flag):
        z = self.z
        f = 0.0
        self.sr_func(x, xo, nx, Os, oo, Mr, mo, 5.12 / 100.0, s_flag, r_flag)
        for i in range(nx):
            f += (z[i] * z[i] - 10.0 * math.cos(2.0 * PI * z[i]) + 10.0)
        return f

    def step_rastrigin_func(self, x, xo, nx, Os, oo, Mr, mo, s_flag, r_flag):
        y, z = self.y, self.z
        f = 0.0
        for i in range(nx):  # operates on the stale global y (NaN on first call)
            if math.fabs(y[i] - Os[oo + i]) > 0.5:
                y[i] = Os[oo + i] + math.floor(2 * (y[i] - Os[oo + i]) + 0.5) / 2
        self.sr_func(x, xo, nx, Os, oo, Mr, mo, 5.12 / 100.0, s_flag, r_flag)
        for i in range(nx):
            f += (z[i] * z[i] - 10.0 * math.cos(2.0 * PI * z[i]) + 10.0)
        return f

    def schwefel_func(self, x, xo, nx, Os, oo, Mr, mo, s_flag, r_flag):
        z = self.z
        f = 0.0
        self.sr_func(x, xo, nx, Os, oo, Mr, mo, 1000.0 / 100.0, s_flag, r_flag)
        for i in range(nx):
            z[i] += 4.209687462275036e+002
            if z[i] > 500:
                f -= (500.0 - math.fmod(z[i], 500)) * math.sin(math.pow(500.0 - math.fmod(z[i], 500), 0.5))
                tmp = (z[i] - 500.0) / 100
                f += tmp * tmp / nx
            elif z[i] < -500:
                f -= (-500.0 + math.fmod(math.fabs(z[i]), 500)) * math.sin(math.pow(500.0 - math.fmod(math.fabs(z[i]), 500), 0.5))
                tmp = (z[i] + 500.0) / 100
                f += tmp * tmp / nx
            else:
                f -= z[i] * math.sin(math.pow(math.fabs(z[i]), 0.5))
        f += 4.189828872724338e+002 * nx
        return f

    def katsuura_func(self, x, xo, nx, Os, oo, Mr, mo, s_flag, r_flag):
        z = self.z
        f = 1.0
        tmp3 = math.pow(1.0 * nx, 1.2)
        self.sr_func(x, xo, nx, Os, oo, Mr, mo, 5.0 / 100.0, s_flag, r_flag)
        for i in range(nx):
            temp = 0.0
            for j in range(1, 33):
                tmp1 = math.pow(2.0, j)
                tmp2 = tmp1 * z[i]
                temp += math.fabs(tmp2 - float(math.floor(tmp2 + 0.5))) / tmp1
            f *= math.pow(1.0 + (i + 1) * temp, 10.0 / tmp3)
        tmp1 = 10.0 / nx / nx
        return f * tmp1 - tmp1

    def bi_rastrigin_func(self, x, xo, nx, Os, oo, Mr, mo, s_flag, r_flag):
        y, z = self.y, self.z
        mu0, d = 2.5, 1.0
        tmpx = [0.0] * nx
        s = 1.0 - 1.0 / (2.0 * math.pow(nx + 20.0, 0.5) - 8.2)
        mu1 = -math.pow((mu0 * mu0 - d) / s, 0.5)
        if s_flag == 1:
            self.shiftfunc(x, xo, y, nx, Os, oo)
        else:
            for i in range(nx):
                y[i] = x[xo + i]   # NOTE: x may alias y (hf03 passes &y[G[2]])
        for i in range(nx):
            y[i] *= 10.0 / 100.0
        for i in range(nx):
            tmpx[i] = 2 * y[i]
            if Os[oo + i] < 0.0:
                tmpx[i] *= -1.
        for i in range(nx):
            z[i] = tmpx[i]
            tmpx[i] += mu0
        tmp1 = 0.0
        tmp2 = 0.0
        for i in range(nx):
            tmp = tmpx[i] - mu0
            tmp1 += tmp * tmp
            tmp = tmpx[i] - mu1
            tmp2 += tmp * tmp
        tmp2 *= s
        tmp2 += d * nx
        tmp = 0.0
        if r_flag == 1:
            self.rotatefunc(z, y, nx, Mr, mo)
            for i in range(nx):
                tmp += math.cos(2.0 * PI * y[i])
        else:
            for i in range(nx):
                tmp += math.cos(2.0 * PI * z[i])
        f = tmp1 if tmp1 < tmp2 else tmp2
        f += 10.0 * (nx - tmp)
        return f

    def grie_rosen_func(self, x, xo, nx, Os, oo, Mr, mo, s_flag, r_flag):
        z = self.z
        f = 0.0
        self.sr_func(x, xo, nx, Os, oo, Mr, mo, 5.0 / 100.0, s_flag, r_flag)
        z[0] += 1.0
        for i in range(nx - 1):
            z[i + 1] += 1.0
            tmp1 = z[i] * z[i] - z[i + 1]
            tmp2 = z[i] - 1.0
            temp = 100.0 * tmp1 * tmp1 + tmp2 * tmp2
            f += (temp * temp) / 4000.0 - math.cos(temp) + 1.0
        tmp1 = z[nx - 1] * z[nx - 1] - z[0]
        tmp2 = z[nx - 1] - 1.0
        temp = 100.0 * tmp1 * tmp1 + tmp2 * tmp2
        f += (temp * temp) / 4000.0 - math.cos(temp) + 1.0
        return f

    def escaffer6_func(self, x, xo, nx, Os, oo, Mr, mo, s_flag, r_flag):
        z = self.z
        self.sr_func(x, xo, nx, Os, oo, Mr, mo, 1.0, s_flag, r_flag)
        f = 0.0
        for i in range(nx - 1):
            temp1 = math.sin(math.sqrt(z[i] * z[i] + z[i + 1] * z[i + 1]))
            temp1 = temp1 * temp1
            temp2 = 1.0 + 0.001 * (z[i] * z[i] + z[i + 1] * z[i + 1])
            f += 0.5 + (temp1 - 0.5) / (temp2 * temp2)
        temp1 = math.sin(math.sqrt(z[nx - 1] * z[nx - 1] + z[0] * z[0]))
        temp1 = temp1 * temp1
        temp2 = 1.0 + 0.001 * (z[nx - 1] * z[nx - 1] + z[0] * z[0])
        f += 0.5 + (temp1 - 0.5) / (temp2 * temp2)
        return f

    def happycat_func(self, x, xo, nx, Os, oo, Mr, mo, s_flag, r_flag):
        z = self.z
        alpha = 1.0 / 8.0
        self.sr_func(x, xo, nx, Os, oo, Mr, mo, 5.0 / 100.0, s_flag, r_flag)
        r2 = 0.0
        sum_z = 0.0
        for i in range(nx):
            z[i] = z[i] - 1.0
            r2 += z[i] * z[i]
            sum_z += z[i]
        return math.pow(math.fabs(r2 - nx), 2 * alpha) + (0.5 * r2 + sum_z) / nx + 0.5

    def hgbat_func(self, x, xo, nx, Os, oo, Mr, mo, s_flag, r_flag):
        z = self.z
        alpha = 1.0 / 4.0
        self.sr_func(x, xo, nx, Os, oo, Mr, mo, 5.0 / 100.0, s_flag, r_flag)
        r2 = 0.0
        sum_z = 0.0
        for i in range(nx):
            z[i] = z[i] - 1.0
            r2 += z[i] * z[i]
            sum_z += z[i]
        return math.pow(math.fabs(math.pow(r2, 2.0) - math.pow(sum_z, 2.0)), 2 * alpha) + (0.5 * r2 + sum_z) / nx + 0.5

    # ------------------------------------------------------------------ hybrid functions
    _HF = {
        1: ([0.2, 0.4, 0.4], ["zakharov_func", "rosenbrock_func", "rastrigin_func"]),
        2: ([0.3, 0.3, 0.4], ["ellips_func", "schwefel_func", "bent_cigar_func"]),
        3: ([0.3, 0.3, 0.4], ["bent_cigar_func", "rosenbrock_func", "bi_rastrigin_func"]),
        4: ([0.2, 0.2, 0.2, 0.4], ["ellips_func", "ackley_func", "schaffer_F7_func", "rastrigin_func"]),
        5: ([0.2, 0.2, 0.3, 0.3], ["bent_cigar_func", "hgbat_func", "rastrigin_func", "rosenbrock_func"]),
        6: ([0.2, 0.2, 0.3, 0.3], ["escaffer6_func", "hgbat_func", "rosenbrock_func", "schwefel_func"]),
        7: ([0.1, 0.2, 0.2, 0.2, 0.3], ["katsuura_func", "ackley_func", "grie_rosen_func", "schwefel_func", "rastrigin_func"]),
        8: ([0.2, 0.2, 0.2, 0.2, 0.2], ["ellips_func", "ackley_func", "rastrigin_func", "hgbat_func", "discus_func"]),
        9: ([0.2, 0.2, 0.2, 0.2, 0.2], ["bent_cigar_func", "rastrigin_func", "grie_rosen_func", "weierstrass_func", "escaffer6_func"]),
        10: ([0.1, 0.1, 0.2, 0.2, 0.2, 0.2], ["hgbat_func", "katsuura_func", "ackley_func", "rastrigin_func", "schwefel_func", "schaffer_F7_func"]),
    }

    def hf(self, k, x, xo, nx, Os, oo, Mr, mo, S, so, s_flag, r_flag):
        Gp, funcs = self._HF[k]
        cf_num = len(Gp)
        G_nx = [0] * cf_num
        tmp = 0
        for i in range(cf_num - 1):
            G_nx[i] = int(math.ceil(Gp[i] * nx))
            tmp += G_nx[i]
        G_nx[cf_num - 1] = nx - tmp
        G = [0] * cf_num
        for i in range(1, cf_num):
            G[i] = G[i - 1] + G_nx[i - 1]
        self.sr_func(x, xo, nx, Os, oo, Mr, mo, 1.0, s_flag, r_flag)
        y, z = self.y, self.z
        for i in range(nx):
            y[i] = z[S[so + i] - 1]
        fit = []
        for i in range(cf_num):
            fit.append(getattr(self, funcs[i])(y, G[i], G_nx[i], Os, oo, Mr, mo, 0, 0))
        f = 0.0
        for i in range(cf_num):
            f += fit[i]
        return f

    # ------------------------------------------------------------------ composition
    def cf_cal(self, x, nx, Os, delta, bias, fit, cf_num):
        w = [0.0] * cf_num
        w_max = 0
        w_sum = 0
        for i in range(cf_num):
            fit[i] += bias[i]
            w[i] = 0
            for j in range(nx):
                w[i] += math.pow(x[j] - Os[i * nx + j], 2.0)
            if w[i] != 0:
                w[i] = math.pow(1.0 / w[i], 0.5) * math.exp(-w[i] / 2.0 / nx / math.pow(delta[i], 2.0))
            else:
                w[i] = INF
            if w[i] > w_max:
                w_max = w[i]
        for i in range(cf_num):
            w_sum = w_sum + w[i]
        if w_max == 0:
            for i in range(cf_num):
                w[i] = 1
            w_sum = cf_num
        f = 0.0
        for i in range(cf_num):
            f = f + w[i] / w_sum * fit[i]
        return f

    # (basic function, lambda transform) per component, exactly as cf01..cf08
    _CF = {
        1: ([10, 20, 30], [0, 100, 200], [("rosenbrock_func", None), ("ellips_func", lambda v: 10000 * v / 1e+10), ("rastrigin_func", None)]),
        2: ([10, 20, 30], [0, 100, 200], [("rastrigin_func", None), ("griewank_func", lambda v: 1000 * v / 100), ("schwefel_func", None)]),
        3: ([10, 20, 30, 40], [0, 100, 200, 300], [("rosenbrock_func", None), ("ackley_func", lambda v: 1000 * v / 100), ("schwefel_func", None), ("rastrigin_func", None)]),
        4: ([10, 20, 30, 40], [0, 100, 200, 300], [("ackley_func", lambda v: 1000 * v / 100), ("ellips_func", lambda v: 10000 * v / 1e+10), ("griewank_func", lambda v: 1000 * v / 100), ("rastrigin_func", None)]),
        5: ([10, 20, 30, 40, 50], [0, 100, 200, 300, 400], [("rastrigin_func", lambda v: 10000 * v / 1e+3), ("happycat_func", lambda v: 1000 * v / 1e+3), ("ackley_func", lambda v: 1000 * v / 100), ("discus_func", lambda v: 10000 * v / 1e+10), ("rosenbrock_func", None)]),
        6: ([10, 20, 20, 30, 40], [0, 100, 200, 300, 400], [("escaffer6_func", lambda v: 10000 * v / 2e+7), ("schwefel_func", None), ("griewank_func", lambda v: 1000 * v / 100), ("rosenbrock_func", None), ("rastrigin_func", lambda v: 10000 * v / 1e+3)]),
        7: ([10, 20, 30, 40, 50, 60], [0, 100, 200, 300, 400, 500], [("hgbat_func", lambda v: 10000 * v / 1000), ("rastrigin_func", lambda v: 10000 * v / 1e+3), ("schwefel_func", lambda v: 10000 * v / 4e+3), ("bent_cigar_func", lambda v: 10000 * v / 1e+30), ("ellips_func", lambda v: 10000 * v / 1e+10), ("escaffer6_func", lambda v: 10000 * v / 2e+7)]),
        8: ([10, 20, 30, 40, 50, 60], [0, 100, 200, 300, 400, 500], [("ackley_func", lambda v: 1000 * v / 100), ("griewank_func", lambda v: 1000 * v / 100), ("discus_func", lambda v: 10000 * v / 1e+10), ("rosenbrock_func", None), ("happycat_func", lambda v: 1000 * v / 1e+3), ("escaffer6_func", lambda v: 10000 * v / 2e+7)]),
    }

    def cf(self, k, x, nx, Os, Mr, r_flag):
        delta, bias, comps = self._CF[k]
        fit = []
        for i, (fn, lam) in enumerate(comps):
            v = getattr(self, fn)(x, 0, nx, Os, i * nx, Mr, i * nx * nx, 1, r_flag)
            fit.append(v if lam is None else lam(v))
        return self.cf_cal(x, nx, Os, delta, bias, fit, len(comps))

    def cf_hybrid(self, hfs, x, nx, Os, Mr, SS, r_flag):  # cf09, cf10
        delta, bias = [10, 30, 50], [0, 100, 200]
        fit = []
        for i, k in enumerate(hfs):
            fit.append(self.hf(k, x, 0, nx, Os, i * nx, Mr, i * nx * nx, SS, i * nx, 1, r_flag))
        return self.cf_cal(x, nx, Os, delta, bias, fit, 3)

    # ------------------------------------------------------------------ dispatcher
    _SIMPLE = {1: "bent_cigar_func", 3: "zakharov_func", 4: "rosenbrock_func", 5: "rastrigin_func",
               6: "schaffer_F7_func", 7: "bi_rastrigin_func", 8: "step_rastrigin_func",
               9: "levy_func", 10: "schwefel_func"}

    def __call__(self, x):
        x = [float(v) for v in x]
        nx, fn = self.nx, self.func_num
        Os, M, SS = self.OShift, self.M, self.SS
        if fn in self._SIMPLE:
            f = getattr(self, self._SIMPLE[fn])(x, 0, nx, Os, 0, M, 0, 1, 1)
        elif 11 <= fn <= 20:
            f = self.hf(fn - 10, x, 0, nx, Os, 0, M, 0, SS, 0, 1, 1)
        elif 21 <= fn <= 28:
            f = self.cf(fn - 20, x, nx, Os, M, 1)
        elif fn == 29:
            f = self.cf_hybrid([5, 6, 7], x, nx, Os, M, SS, 1)
        elif fn == 30:
            f = self.cf_hybrid([5, 8, 9], x, nx, Os, M, SS, 1)
        else:
            raise ValueError("F2 has been deleted / only 30 functions")
        return f + 100.0 * fn
