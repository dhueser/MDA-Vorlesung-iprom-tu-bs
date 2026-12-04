import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import t

SEED = 42
N_MC = 50000000
n_st = 500

c_KS = 5.10 # nm/V
u_c = 0.02 # nm/V
x = np.array([111.0, 109.5, 110.3, 109.8, 110.9, 110.7, 110.2, 110.5, 110.3, 111.1])

nu0_SIP = 8 # strongly informative prior
sigma_vor = 0.6 # V, angenommene Streuung einer Einzelmessung

def cum_posterior(y):
    y_sort = np.sort(y)
    P_cum = np.arange(1, N_MC + 1) / N_MC
    i_li = np.argmin(np.abs(P_cum - 0.025))
    i_re = np.argmin(np.abs(P_cum - 0.975))
    return y_sort, P_cum, y_sort[i_li], y_sort[i_re]

if __name__ == "__main__":
    J = len(x)
    x_bar = np.mean(x)
    s_x = np.std(x, ddof=1)
    u_x = s_x / np.sqrt(J)

    y_freq_bar = x_bar * c_KS
    u_y_freq = np.sqrt(c_KS**2 * u_x**2 + x_bar**2 * u_c**2)

    rng = np.random.default_rng(SEED)
    C_MCsample = rng.normal(loc=c_KS, scale=u_c, size=N_MC)

    q_95 = t.ppf(0.975, df=J-1)

# Plug-in: Die Einzelwertvarianz wird bei s_x**2 festgehalten.
    x_plugin = rng.normal(loc=x_bar, scale=u_x, size=N_MC)
    y_plugin = C_MCsample * x_plugin
    y_plug_bar = np.mean(y_plugin)
    u_y_plug = np.std(y_plugin, ddof=1)

    ys_plugin, P_plugin, y1_plug, y2_plug = cum_posterior(y_plugin)

# Unbekannte Einzelwertvarianz: direkte Ziehung aus der t-Verteilung
    nu_ast = nu0_SIP + J - 1
    v_0 = sigma_vor**2   # V^2, Varianzskala der Prior
    v_ast = (nu0_SIP * v_0 + (J - 1) * s_x**2) / nu_ast
    a_ast = np.sqrt(v_ast / J)

    x_full = x_bar + a_ast * rng.standard_t(df=nu_ast, size=N_MC)
    y_full = C_MCsample * x_full
    y_full_bar = np.mean(y_full)
    u_y_full = np.std(y_full, ddof=1)

    ys_full, P_full, y1_full, y2_full = cum_posterior(y_full)

# Ergebnisse
    print(f"t-Quantil {q_95:.2f}")
    print('J-1', J-1, f"s_x: {s_x:.3f}, sqrt(v_0): {sigma_vor:.3f}")
    print(f"nu_ast: {nu_ast:d}, a_ast: {a_ast:.3f}")
    print(f"Schaetzwerte y: {y_freq_bar:.3f}, {y_plug_bar:.3f}, {y_full_bar:.3f}")
    print(f"u(y): {u_y_freq:.3f}, {u_y_plug:.3f}, {u_y_full:.3f}")
    print('---- Ueberdeckungsintervalle ----')
    y1_freq = y_freq_bar - q_95*u_y_freq
    y2_freq = y_freq_bar + q_95*u_y_freq
    print(f"[{y1_freq:.3f}, {y2_freq:.3f}]")
    print(f"[{y1_plug:.3f}, {y2_plug:.3f}]")
    print(f"[{y1_full:.3f}, {y2_full:.3f}]")
    print(f"{2*q_95*u_y_freq:.3f}, {y2_plug-y1_plug:.3f}, {y2_full-y1_full:.3f}")

# Plotten
    plt.figure()
    plt.plot(
        ys_plugin[0::n_st], P_plugin[0::n_st], 
        'b-', label=r'Plug-in: $s_x^2$ festgehalten'
    )
    plt.plot(
        ys_full[0::n_st], P_full[0::n_st],
        'r--', label='Unbekannte Einzelwertvarianz'
    )
    plt.grid()
    plt.xlabel(r'Ausdehnung $y$ / nm')
    plt.ylabel('Wahrscheinlichkeit')
    plt.title(
        r'$\nu_0$ = ' + str(nu0_SIP) + r', $\sqrt{v_0}$ = ' 
        + "{:1.2f}".format(sigma_vor) + ' V'
    )
    plt.legend()
    plt.show()