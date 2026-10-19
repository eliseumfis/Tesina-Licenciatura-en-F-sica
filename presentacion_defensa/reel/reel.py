"""Reel de Instagram (1080x1920, ~60 s) basado en la tesina:
"Movimiento de partículas cargadas en un agujero negro diónico rodeado por quintaesencia".
Física: parámetros por defecto del proyecto (M=1, Q=0.8, Qe=0.48, Qm=0.64, gamma=0.05, m=1, q=0.5).
"""
import sys
sys.path.insert(0, "/home/claude/gifs"); sys.path.insert(0, "/home/claude/reel")
import numpy as np
from scipy.optimize import minimize_scalar
import comun as C
from manim import *

config.pixel_width = 1080
config.pixel_height = 1920
config.frame_width = 9
config.frame_height = 16
config.frame_rate = 30
config.background_color = "#0b1020"

FONT = "EB Garamond"
AZ = "#5dade2"; RO = "#ff6b6b"; VE = "#58d68d"; AM = "#f7c948"; MO = "#bb8fce"; GR = "#8a93a6"
Tex_ = lambda s, **k: MathTex(s, **k)


def T(s, size=40, color=WHITE, **k):
    return Text(s, font=FONT, font_size=size, color=color, **k)


def curva(xy, color, width=4):
    m = VMobject(stroke_color=color, stroke_width=width)
    m.set_points_as_corners([np.array([x, y, 0]) for x, y in xy])
    return m


def caption(s, y=-6.3, size=38, color=WHITE):
    return T(s, size, color).move_to([0, y, 0])


# ---------------------------------------------------------------- 1. Gancho (6 s)
class S1Gancho(Scene):
    def construct(self):
        kw = dict(q=0.0, Qe=0.3, Q=0.3, g=0.001)
        E = C.Vpm(7.0, 3.6, **kw)[0]
        lam, r = C.integra_radial(E, 3.6, 7.0, 22.0, sgn=+1, npts=7000, **kw)
        ph = 3.6*lam
        s = 0.29
        rh = C.horizontes(Q=0.3, g=0.001)[1]
        pts = [(s*ri*np.cos(p), s*ri*np.sin(p) + 0.6) for ri, p in zip(r, ph)]
        hole = Circle(radius=s*rh, fill_color=BLACK, fill_opacity=1, stroke_color=AM, stroke_width=3).shift(UP*0.6)
        glow = VGroup(*[Circle(radius=s*rh + 0.07*k, stroke_color=AM, stroke_opacity=0.35 - 0.06*k, stroke_width=6).shift(UP*0.6) for k in range(5)])
        orb = curva(pts, AZ, 2.2)
        t1 = T("¿Cómo se mueve una carga", 54).move_to([0, 6.4, 0])
        t2 = T("cerca de un agujero negro", 54).move_to([0, 5.6, 0])
        t3 = T("con carga magnética?", 54, AM).move_to([0, 4.8, 0])
        sub = T("Tesina · Licenciatura en Física", 34, GR).move_to([0, -4.6, 0])
        sub2 = T("M. Jélvez — Universidad de Valparaíso", 34, GR).move_to([0, -5.3, 0])
        self.play(FadeIn(glow), GrowFromCenter(hole), Write(t1), run_time=1.0)
        self.play(Write(t2), Write(t3), Create(orb, rate_func=linear), run_time=3.5)
        self.play(FadeIn(sub), FadeIn(sub2), run_time=0.8)
        self.wait(0.7)


# ---------------------------------------------------------------- 2. Horizontes (8 s)
class S2Horizontes(Scene):
    def construct(self):
        tit = T("1 · La geometría", 46, AM).move_to([0, 7.0, 0])
        eq = Tex_(r"B(r)=1-\frac{2M}{r}+\frac{Q^2}{r^2}-\gamma r", font_size=54).move_to([0, 5.7, 0])
        ax = Axes(x_range=[0, 24, 4], y_range=[-1.2, 1.2, 0.5], x_length=8, y_length=6,
                  axis_config={"color": GR, "include_tip": False}).move_to([0, 0.6, 0])
        lab = VGroup(Tex_("r/M", font_size=34, color=GR).next_to(ax.x_axis, DOWN, buff=0.25).shift(RIGHT*3.4),
                     Tex_("B(r)", font_size=34, color=GR).next_to(ax.y_axis, UP, buff=0.1))
        g = ValueTracker(0.0)
        rr = np.linspace(0.12, 24, 900)

        def graf():
            y = np.clip(C.B(rr, g=g.get_value()), -1.2, 1.2)
            return ax.plot_line_graph(rr, y, line_color=AZ, add_vertex_dots=False, stroke_width=5)
        G = always_redraw(graf)
        rn = ax.plot_line_graph(rr, np.clip(C.B(rr, g=0), -1.2, 1.2), line_color=GR, add_vertex_dots=False, stroke_width=2)

        def puntos():
            hs = [h for h in C.horizontes(g=g.get_value()) if h < 24]
            cols = [VE, RO, AM]
            return VGroup(*[Dot(ax.c2p(h, 0), radius=0.11, color=cols[i]) for i, h in enumerate(hs)])
        P = always_redraw(puntos)
        gtxt = always_redraw(lambda: Tex_(rf"\gamma={g.get_value():.3f}", font_size=44, color=AZ).move_to([2.2, 3.6, 0]))
        cap1 = caption("Sin quintaesencia: 2 horizontes", -4.9)
        cap2 = caption("Con quintaesencia aparece un 3.er horizonte:", -4.9, 36)
        cap3 = caption("el horizonte cosmológico r₊₊", -5.6, 36, AM)
        self.play(FadeIn(tit), Write(eq), Create(ax), FadeIn(lab), run_time=1.2)
        self.add(rn, G, P, gtxt)
        self.play(FadeIn(cap1), run_time=0.5)
        self.wait(0.6)
        self.play(FadeOut(cap1), FadeIn(cap2), FadeIn(cap3), g.animate.set_value(0.08), run_time=4.0, rate_func=smooth)
        self.wait(1.7)


# ---------------------------------------------------------------- 3. Potencial efectivo (8 s)
class S3Potencial(Scene):
    def construct(self):
        K = 4.0
        rm_, rp_, rpp_ = C.horizontes()
        res = minimize_scalar(lambda x: -C.Vpm(x, K)[0], bounds=(2, 6), method="bounded")
        rU, EU = res.x, -res.fun
        tit = T("2 · El potencial efectivo", 46, AM).move_to([0, 7.0, 0])
        eq = Tex_(r"\dot r^{2}=\big[E-V_+(r)\big]\big[E-V_-(r)\big]", font_size=50).move_to([0, 5.8, 0])
        ax = Axes(x_range=[0, 18, 3], y_range=[0, 1.1, 0.25], x_length=8, y_length=6.5,
                  axis_config={"color": GR, "include_tip": False}).move_to([0, 0.5, 0])
        lab = VGroup(Tex_("r/M", font_size=34, color=GR).next_to(ax.x_axis, DOWN, buff=0.25).shift(RIGHT*3.4),
                     Tex_("V_+(r)", font_size=34, color=GR).next_to(ax.y_axis, UP, buff=0.1))
        r = np.linspace(rp_ + 1e-3, rpp_ - 1e-3, 700)
        V = ax.plot_line_graph(r, C.Vpm(r, K)[0], line_color=WHITE, add_vertex_dots=False, stroke_width=5)
        E = ValueTracker(0.72)

        def linea():
            e = E.get_value()
            col = VE if e > EU + 2e-3 else (RO if abs(e - EU) <= 2e-3 else AZ)
            ln = Line(ax.c2p(0, e), ax.c2p(18, e), color=col, stroke_width=4)
            rts = [x.real for x in np.roots(C.P5coef(e, K)) if abs(x.imag) < 1e-7 and rp_ < x.real < rpp_]
            ds = VGroup(*[Dot(ax.c2p(x, e), radius=0.1, color=col) for x in rts])
            return VGroup(ln, ds)
        Lm = always_redraw(linea)
        top = Dot(ax.c2p(rU, EU), color=RO, radius=0.1)
        topl = Tex_("r_U", font_size=36, color=RO).next_to(top, UP, buff=0.15)

        def cap():
            e = E.get_value()
            if e < EU - 2e-3:
                return VGroup(caption("Energía bajo la barrera: dos retornos", -5.0, 38, AZ),
                              caption("órbita ligada  o  dispersión", -5.7, 36, GR))
            if e <= EU + 2e-3:
                return VGroup(caption("En la cima: órbita circular inestable", -5.0, 38, RO), VMobject())
            return VGroup(caption("Sobre la barrera: no hay retorno", -5.0, 38, VE),
                          caption("la partícula es capturada", -5.7, 36, GR))
        Cp = always_redraw(cap)
        etx = always_redraw(lambda: Tex_(rf"E={E.get_value():.3f}", font_size=42).move_to([2.3, 3.9, 0]))
        self.play(FadeIn(tit), Write(eq), Create(ax), FadeIn(lab), run_time=1.0)
        self.play(Create(V), FadeIn(top), FadeIn(topl), run_time=1.0)
        self.add(Lm, Cp, etx)
        self.play(E.animate.set_value(EU), run_time=2.6, rate_func=smooth)
        self.wait(0.6)
        self.play(E.animate.set_value(1.0), run_time=1.8)
        self.wait(1.0)


# ---------------------------------------------------------------- 4. Cono de Poincaré (10 s)
class S4Cono(ThreeDScene):
    def construct(self):
        g, qq, K = 0.005, -6.5, 7.75
        E = C.Vpm(7.45, K, q=qq, g=g)[0]
        Jc = np.hypot(K, qq*C.Qm)
        thc = np.arccos(-qq*C.Qm/Jc)
        lam, rl = C.integra_radial(E, K, 7.45, 3.2, sgn=+1, npts=5000, q=qq, g=g)
        al = Jc*lam
        s = 0.22
        P = np.stack([s*rl*np.sin(thc)*np.cos(al), s*rl*np.sin(thc)*np.sin(al), s*rl*np.cos(thc) - 1.4], axis=1)
        self.set_camera_orientation(phi=68*DEGREES, theta=-50*DEGREES, zoom=1.25)
        tit = T("3 · El vector de Poincaré", 46, AM).move_to([0, 7.0, 0])
        eq = Tex_(r"\vec{\mathcal{J}}=\vec L-qQ_m\,\hat r", font_size=60).move_to([0, 5.7, 0])
        eq2 = Tex_(r"\cos\theta_c=-\frac{qQ_m}{\sqrt{K^2+q^2Q_m^2}}", font_size=48).move_to([0, 4.3, 0])
        cap1 = caption("El momento angular L no se conserva...", -5.6, 36)
        cap2 = caption("...pero el vector de Poincaré sí:", -6.3, 36, AM)
        cap3 = caption("la carga queda atrapada en un cono", -7.0, 36, AM)
        for m in (tit, eq, eq2, cap1, cap2, cap3):
            self.add_fixed_in_frame_mobjects(m); self.remove(m)
        L = s*15.5
        cone = Surface(lambda u, v: np.array([v*L*np.sin(thc)*np.cos(u), v*L*np.sin(thc)*np.sin(u), v*L*np.cos(thc) - 1.4]),
                       u_range=[0, TAU], v_range=[0, 1], resolution=(32, 8), fill_opacity=0.12,
                       checkerboard_colors=[AZ, AZ], stroke_color=AZ, stroke_width=0.4, stroke_opacity=0.4)
        arrow = Arrow3D(start=np.array([0, 0, -1.4]), end=np.array([0, 0, 2.8]), color=AM)
        bh = Sphere(radius=0.4, resolution=(16, 16)).set_color(BLACK).shift(DOWN*0 + np.array([0, 0, -1.4]))
        t = ValueTracker(2)
        orb = always_redraw(lambda: VMobject(stroke_color=RO, stroke_width=3).set_points_as_corners(P[:max(2, int(t.get_value()))]))
        self.play(FadeIn(tit), Write(eq), run_time=1.0)
        self.play(Create(cone), FadeIn(bh), Create(arrow), FadeIn(cap1), run_time=1.2)
        self.add(orb)
        self.begin_ambient_camera_rotation(rate=0.35)
        self.play(t.animate.set_value(len(P) - 1), FadeIn(eq2), FadeIn(cap2), FadeIn(cap3), run_time=6.8, rate_func=linear)
        self.wait(1.0)


# ---------------------------------------------------------------- 5. Oscilador angular (7 s)
class S5Theta(Scene):
    def construct(self):
        K, J = 4.0, 3.0
        Jc = np.hypot(K, C.q*C.Qm); Tt = 2*np.pi/Jc
        lam = np.linspace(0, 2*Tt, 600)
        th = np.degrees(C.theta_lambda(lam, K, J))
        tit = T("4 · Movimiento angular exacto", 46, AM).move_to([0, 7.0, 0])
        eq = Tex_(r"\cos\theta(\lambda)=\xi_0+\mathcal{A}\cos\!\left[\mathcal{J}(\lambda-\lambda_0)\right]", font_size=46).move_to([0, 5.8, 0])
        eq2 = Tex_(r"T_\theta=\frac{2\pi}{\mathcal J}", font_size=56, color=AM).move_to([0, 4.4, 0])
        ax = Axes(x_range=[0, 2*Tt, 0.5], y_range=[40, 150, 20], x_length=8, y_length=5.5,
                  axis_config={"color": GR, "include_tip": False}).move_to([0, -0.2, 0])
        lab = VGroup(Tex_(r"\lambda", font_size=40, color=GR).next_to(ax.x_axis, DOWN, buff=0.25).shift(RIGHT*3.6),
                     Tex_(r"\theta\ (^\circ)", font_size=36, color=GR).next_to(ax.y_axis, UP, buff=0.1))
        l1 = DashedLine(ax.c2p(0, th.max()), ax.c2p(2*Tt, th.max()), color=RO)
        l2 = DashedLine(ax.c2p(0, th.min()), ax.c2p(2*Tt, th.min()), color=AZ)
        t1 = Tex_(rf"\theta_1={th.max():.2f}^\circ", font_size=34, color=RO).next_to(l1, UP, buff=0.1).align_to(l1, RIGHT)
        t2 = Tex_(rf"\theta_2={th.min():.2f}^\circ", font_size=34, color=AZ).next_to(l2, DOWN, buff=0.1).align_to(l2, RIGHT)
        cur = ax.plot_line_graph(lam, th, line_color=WHITE, add_vertex_dots=False, stroke_width=5)
        cap1 = caption("En tiempo de Mino, θ es un", -5.8, 38)
        cap2 = caption("oscilador armónico", -6.5, 38, AM)
        self.play(FadeIn(tit), Write(eq), Create(ax), FadeIn(lab), run_time=1.2)
        self.play(Create(l1), Create(l2), FadeIn(t1), FadeIn(t2), run_time=0.6)
        self.play(Create(cur, rate_func=linear), FadeIn(eq2), FadeIn(cap1), FadeIn(cap2), run_time=4.2)
        self.wait(1.0)


# ---------------------------------------------------------------- 6. Cuatro regímenes (10 s)
class S6Regimenes(Scene):
    def construct(self):
        K, J = 4.0, 3.0
        rm_, rp_, rpp_ = C.horizontes()
        res = minimize_scalar(lambda x: -C.Vpm(x, K)[0], bounds=(2, 6), method="bounded")
        rU, EU = res.x, -res.fun
        rts = lambda E: sorted(x.real for x in np.roots(C.P5coef(E, K)) if abs(x.imag) < 1e-8)
        ra = rts(0.8)
        la, r_a = C.integra_radial(0.8, K, ra[1], 9.0, sgn=-1, npts=3000)
        lb, rb = C.integra_radial(0.8, K, ra[2], 2.0, sgn=+1, npts=1500, rmax=rpp_ - 1e-3)
        lb2 = np.concatenate([-lb[::-1], lb[1:]]); rb2 = np.concatenate([rb[::-1], rb[1:]]); lb2 -= lb2[0]
        Ec = EU*(1 - 2e-7); rc = rts(Ec); r1 = [x for x in rc if rp_ < x < rU][-1]
        lc, r_c = C.integra_radial(Ec, K, r1, 20.0, sgn=-1, npts=4000)
        ld, r_d = C.integra_radial(0.96, K, rpp_ - 1e-3, 3.0, sgn=-1, npts=2000, rmin=rm_ + 0.05)
        datos = [(la, r_a, 3.0, AZ, "Ligada"), (lb2, rb2, 19, MO, "Dispersión"),
                 (lc, r_c, 3.5, RO, "Crítica"), (ld, r_d, 19, VE, "Captura")]
        centros = [(-2.2, 1.9), (2.2, 1.9), (-2.2, -2.9), (2.2, -2.9)]
        R = 1.95
        tit = T("5 · Cuatro destinos posibles", 46, AM).move_to([0, 7.0, 0])
        eq = Tex_(r"\left(\frac{dr}{d\lambda}\right)^{2}=\mathcal{P}_5(r)", font_size=56).move_to([0, 5.6, 0])
        panels, orbs = VGroup(), []
        for (l, r, lim, col, nom), (cx, cy) in zip(datos, centros):
            ph = C.phi_lambda(l, K, J)
            k = R/lim
            pts = [(cx + k*ri*np.cos(p), cy + k*ri*np.sin(p)) for ri, p in zip(r, ph)]
            box = Square(side_length=2*R + 0.2, stroke_color=GR, stroke_width=1.2).move_to([cx, cy, 0])
            hp = Circle(radius=k*rp_, stroke_color=GR, stroke_width=2).move_to([cx, cy, 0])
            hp.set_stroke(opacity=0.8)
            hole = Circle(radius=k*rp_, fill_color=BLACK, fill_opacity=1, stroke_width=0).move_to([cx, cy, 0])
            extra = VGroup()
            if lim > 10:
                extra = DashedVMobject(Circle(radius=k*rpp_, stroke_color=GR, stroke_width=1.5).move_to([cx, cy, 0]), num_dashes=40)
            nm = T(nom, 36, col).next_to(box, UP, buff=0.1)
            panels.add(VGroup(box, extra, hole, hp, nm))
            orbs.append(curva(pts, col, 2.5))
        cap1 = caption("Las funciones de Lauricella resuelven", -6.2, 36)
        cap2 = caption("las cuatro familias en forma cerrada", -6.9, 36, AM)
        self.play(FadeIn(tit), Write(eq), FadeIn(panels), run_time=1.2)
        self.play(*[Create(o, rate_func=linear) for o in orbs], FadeIn(cap1), FadeIn(cap2), run_time=7.6)
        self.wait(1.2)


# ---------------------------------------------------------------- 7. Observables (8 s)
class S7Observables(Scene):
    def construct(self):
        tit = T("6 · Observables", 46, AM).move_to([0, 7.0, 0])
        # precesión (Q=0.3, gamma=0.001, J=3.6, q=0)
        kw = dict(q=0.0, Qe=0.3, Q=0.3, g=0.001)
        E = C.Vpm(7.0, 3.6, **kw)[0]
        lam, r = C.integra_radial(E, 3.6, 7.0, 26.0, sgn=+1, npts=8000, **kw)
        ph = 3.6*lam
        k = 2.4/13
        cy = 2.9
        ros = curva([(k*ri*np.cos(p), cy + k*ri*np.sin(p)) for ri, p in zip(r, ph)], AZ, 2)
        eqp = Tex_(r"\Delta\varphi=2\pi\left(\frac{J}{r_0^{2}\sqrt{-\mathcal{R}''(r_0)/2}}-1\right)", font_size=40).move_to([0, 5.9, 0])
        bh1 = Dot([0, cy, 0], radius=0.09, color=AM)
        lp = caption("Precesión del periastro", 0.2, 36, AZ)
        # deflexión (Q=0.3, gamma=0.001, E=1, b=6.5)
        from g10_deflexion_core import traza
        cols = [AZ, WHITE, RO]
        qs = [-0.15, 0.0, 0.15]
        cy2 = -2.9
        kk = 0.13
        defl = []
        for qv, c in zip(qs, cols):
            X, Y, d = traza(qv, 6.5)
            msk = (X > -32) & (X < 32) & (Y > -24) & (Y < 20)
            defl.append(curva([(kk*x, cy2 + kk*y) for x, y in zip(X[msk], Y[msk])], c, 3))
        bh2 = Circle(radius=kk*1.95, fill_color=BLACK, fill_opacity=1, stroke_color=AM, stroke_width=2).move_to([0, cy2, 0])
        ld = caption("Deflexión:  q < 0  más,  q > 0  menos", -0.8, 34, GR)
        leg = VGroup(T("q = −0.15", 30, AZ), T("q = 0", 30, WHITE), T("q = +0.15", 30, RO)).arrange(RIGHT, buff=0.5).move_to([0, -6.9, 0])
        self.play(FadeIn(tit), Write(eqp), FadeIn(bh1), run_time=1.0)
        self.play(Create(ros, rate_func=linear), FadeIn(lp), run_time=3.2)
        self.play(FadeIn(bh2), FadeIn(ld), FadeIn(leg), *[Create(d_, rate_func=linear) for d_ in defl], run_time=2.8)
        self.wait(1.0)


# ---------------------------------------------------------------- 8. Cierre (5 s)
class S8Cierre(Scene):
    def construct(self):
        l1 = T("Todo resuelto en forma analítica", 46).move_to([0, 3.6, 0])
        eqs = VGroup(Tex_(r"\wp(\lambda;\,g_2,g_3)", font_size=60, color=AZ),
                     Tex_(r"F_D^{(4)}\!\left(\tfrac12;\tfrac12,\tfrac12,\tfrac12,\tfrac12;\tfrac32;x_2,\dots,x_5\right)", font_size=44, color=AM)
                     ).arrange(DOWN, buff=0.6).move_to([0, 1.3, 0])
        l2 = T("Weierstrass · Lauricella · Poincaré", 36, GR).move_to([0, -0.8, 0])
        n1 = T("Mauro Jélvez", 54, WHITE).move_to([0, -3.4, 0])
        n2 = T("Licenciatura en Física", 38, GR).move_to([0, -4.3, 0])
        n3 = T("Universidad de Valparaíso", 38, GR).move_to([0, -5.0, 0])
        self.play(Write(l1), run_time=1.0)
        self.play(FadeIn(eqs, shift=UP*0.3), FadeIn(l2), run_time=1.2)
        self.play(FadeIn(VGroup(n1, n2, n3), shift=UP*0.3), run_time=1.0)
        self.wait(1.3)
