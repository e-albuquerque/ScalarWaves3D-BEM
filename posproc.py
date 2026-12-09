"""
Pós-processamento didático para o código QUADTHSH (MEC 3D - Ondas Escalares).

Lê os resultados numéricos do nó monitorado em 'disp_trac.dat', calcula a
solução analítica unidimensional correspondente (Dominguez, 1993, Seção 3.4 /
Figura 3.12a - Cubo submetido a fluxo uniforme prescrito) e gera gráficos
comparativos de potencial/deslocamento |u| e fluxo/força de superfície |q|.
"""

import os
import re
import numpy as np
import matplotlib.pyplot as plt
import meshio
from input_data import input_data


def compute_analytical_frequencies(modes, length, wave_velocity):
    """
    Calcula as frequências naturais de ressonância analíticas (rad/s) para um
    domínio unidimensional de comprimento L fixo em xi = 0 (u = 0) e submetido
    a fluxo prescrito em xi = L (du/dxi = q0):

        omega_n = (2*n + 1) * pi * c / (2 * L),   n = 0, 1, 2, ...
    """
    n_arr = np.asarray(modes, dtype=float)
    return (2.0 * n_arr + 1.0) * np.pi * wave_velocity / (2.0 * length)


def compute_analytical_response(omega, length, wave_velocity, q0, xi_pos):
    """
    Calcula a solução analítica harmônica 1D da equação de Helmholtz
        d^2 u / d(xi)^2 + k^2 * u = 0,   k = omega / c
    com condições de contorno u(0) = 0 e (du/dxi)(L) = q0:

        u(xi, omega) = [q0 / (k * cos(k * L))] * sin(k * xi)

    Para o nó na face excitada (xi = L), reduz-se à expressão clássica:
        u(L, omega)  = (q0 / k) * tan(k * L)

    Retorna:
        u_val (ndarray): Potencial/deslocamento analítico na coordenada xi_pos.
        q_face (ndarray): Fluxo normal analítico na face onde o nó está situado:
                          - face excitada (xi = L): +q0
                          - face engastada/potencial nulo (xi = 0): -q0 / cos(k*L)
                          - faces laterais isoladas (0 < xi < L): 0
    """
    omega_arr = np.asarray(omega, dtype=float)
    k = omega_arr / wave_velocity
    cos_kL = np.cos(k * length)

    # Evita divisão por zero exata sobre k = 0 e sobre as assíntotas cos(k*L) = 0
    is_zero_k = np.abs(k) < 1.0e-12
    safe_k = np.where(is_zero_k, 1.0, k)
    safe_cos = np.where(np.abs(cos_kL) < 1.0e-12, np.nan, cos_kL)

    # Trata limite estático omega -> 0 (u(xi) -> q0 * xi)
    u_val = np.where(
        is_zero_k,
        q0 * xi_pos,
        (q0 / (safe_k * safe_cos)) * np.sin(k * xi_pos),
    )

    if np.isclose(xi_pos, length, atol=1.0e-6):
        q_face = np.full_like(omega_arr, q0, dtype=float)
    elif np.isclose(xi_pos, 0.0, atol=1.0e-6):
        q_face = -q0 / safe_cos
    else:
        q_face = np.zeros_like(omega_arr, dtype=float)

    return u_val, q_face


def detect_1d_problem_setup(inp_params, tracked_coords):
    """
    Identifica automaticamente a direção de propagação 1D (X, Y ou Z), o
    comprimento L do cubo, o fluxo prescrito q0 e a posição xi_pos do nó
    monitorado a partir de input_data.py e da malha Gmsh (.msh).
    """
    wave_velocity = float(inp_params.get('wave_velocity', 100.0))
    bound_cond = inp_params.get('bound_cond', {})
    msh_path = inp_params.get('file_name', 'cube') + '.msh'

    # Valores padrão (cubo 6x6x6 m com q0 = 50)
    length = 6.0
    q0 = 50.0
    axis_idx = 2
    axis_name = 'Z'
    xi_zero = 0.0

    # Extrai o valor de fluxo não nulo definido em input_data.py
    excited_surface = None
    clamped_surface = None
    for surf_name, bc in bound_cond.items():
        val_complex = complex(bc['value'][0], bc['value'][1])
        if bc['type'] == 0:
            clamped_surface = surf_name
        elif bc['type'] == 1 and abs(val_complex) > 0.0:
            excited_surface = surf_name
            q0 = abs(val_complex)

    if os.path.exists(msh_path) and clamped_surface and excited_surface:
        mesh = meshio.read(msh_path)
        coords = mesh.points
        cells = mesh.cells_dict['quad9']
        phys_tags = mesh.cell_data_dict['gmsh:physical']['quad9']
        field_data = mesh.field_data

        clamped_tag = field_data[clamped_surface][0]
        excited_tag = field_data[excited_surface][0]

        clamped_pts = coords[np.unique(cells[phys_tags == clamped_tag])]
        excited_pts = coords[np.unique(cells[phys_tags == excited_tag])]

        # Identifica o eixo perpendicular às faces u=0 e q=q0
        for d, name in enumerate(('X', 'Y', 'Z')):
            c_mean = np.mean(clamped_pts[:, d])
            e_mean = np.mean(excited_pts[:, d])
            if np.std(clamped_pts[:, d]) < 1.0e-6 and abs(e_mean - c_mean) > 1.0e-3:
                axis_idx = d
                axis_name = name
                xi_zero = c_mean
                length = abs(e_mean - c_mean)
                break

    if tracked_coords is not None:
        xi_pos = abs(tracked_coords[axis_idx] - xi_zero)
    else:
        xi_pos = length

    return {
        'length': length,
        'wave_velocity': wave_velocity,
        'q0': q0,
        'axis_idx': axis_idx,
        'axis_name': axis_name,
        'xi_pos': xi_pos,
        'clamped_surface': clamped_surface,
        'excited_surface': excited_surface,
    }


def read_disp_trac(filename='disp_trac.dat'):
    """
    Lê o cabeçalho (nó monitorado e coordenadas) e a tabela de resultados
    por frequência gerada pelo código Fortran QUADTHSH em 'disp_trac.dat'.

    Colunas de disp_trac.dat:
        0: FREQUENCY | 1: RE_DISP | 2: IM_DISP | 3: ABS_DISP
                     | 4: RE_TRAC | 5: IM_TRAC | 6: ABS_TRAC
    """
    tracked_node = None
    tracked_coords = None

    with open(filename, 'r', encoding='utf-8', errors='replace') as f:
        for line in f:
            if line.startswith('#'):
                match = re.search(
                    r'TRACKED\s+NODE\s*=\s*(\d+)\s+COORDINATES\s*=\s*'
                    r'([+-]?\d+\.?\d*(?:[Ee][+-]?\d+)?)\s+'
                    r'([+-]?\d+\.?\d*(?:[Ee][+-]?\d+)?)\s+'
                    r'([+-]?\d+\.?\d*(?:[Ee][+-]?\d+)?)',
                    line,
                )
                if match:
                    tracked_node = int(match.group(1))
                    tracked_coords = np.array([
                        float(match.group(2)),
                        float(match.group(3)),
                        float(match.group(4)),
                    ])

    raw = np.loadtxt(filename, comments='#')
    data = np.atleast_2d(raw)
    if data.size == 0 or data.shape[1] < 7:
        raise ValueError(f"Arquivo '{filename}' vazio ou com formato inesperado.")

    return {
        'tracked_node': tracked_node,
        'tracked_coords': tracked_coords,
        'freq': data[:, 0],
        're_disp': data[:, 1],
        'im_disp': data[:, 2],
        'abs_disp': data[:, 3],
        're_trac': data[:, 4],
        'im_trac': data[:, 5],
        'abs_trac': data[:, 6],
    }


def main():
    disp_trac_file = 'disp_trac.dat'
    output_plot = 'result_plot.png'

    # 1. Lê resultados numéricos do BEM (disp_trac.dat)
    results = read_disp_trac(disp_trac_file)
    freq_num = results['freq']
    u_num_abs = results['abs_disp']
    q_num_abs = results['abs_trac']
    tracked_node = results['tracked_node']
    tracked_coords = results['tracked_coords']

    # 2. Configura parâmetros físicos e solução analítica 1D
    inp_params = input_data()
    setup = detect_1d_problem_setup(inp_params, tracked_coords)

    L = setup['length']
    c = setup['wave_velocity']
    q0 = setup['q0']
    xi_pos = setup['xi_pos']
    axis_name = setup['axis_name']

    w_res = compute_analytical_frequencies([0, 1, 2], L, c)
    w1 = w_res[0]

    print("=== Parâmetros Físicos e Analíticos (Ondas Escalares 3D - QUADTHSH) ===")
    print(f"  Dimensão do cubo L                = {L:.2f} m")
    print(f"  Velocidade de propagação da onda  = {c:.2f} m/s")
    print(f"  Fluxo prescrito na face excitada  = {q0:.2f} (face '{setup['excited_surface']}')")
    print(f"  Face com potencial nulo (u = 0)   = '{setup['clamped_surface']}'")
    print(f"  Direção de propagação 1D          = eixo {axis_name}")
    if tracked_node is not None and tracked_coords is not None:
        coords_tuple = tuple(float(v) for v in tracked_coords)
        print(f"  Nó monitorado (tracked_node)      = {tracked_node} em {coords_tuple} "
              f"({axis_name} = {xi_pos:.2f} m)")
    print(f"  1ª frequência de ressonância (w1) = {w1:.2f} rad/s")
    print(f"  2ª frequência de ressonância (w2) = {w_res[1]:.2f} rad/s")
    print(f"  Registros lidos de {disp_trac_file:<14} = {len(freq_num)} frequência(s)\n")

    # Comparação pontual nas frequências simuladas
    u_exact_pts, q_exact_pts = compute_analytical_response(freq_num, L, c, q0, xi_pos)
    print(f"{'omega (rad/s)':>14} | {'w/w1':>8} | {'|u| BEM':>12} | {'|u| Analít.':>12} | "
          f"{'Erro Rel. (%)':>13} | {'|q| BEM':>10} | {'|q| Analít.':>11}")
    print("-" * 92)
    for w_i, u_b, u_a, q_b, q_a in zip(
        freq_num, u_num_abs, np.abs(u_exact_pts), q_num_abs, np.abs(q_exact_pts)
    ):
        rel_err = 100.0 * abs(u_b - u_a) / u_a if u_a > 1.0e-12 else 0.0
        print(f"{w_i:14.4f} | {w_i / w1:8.4f} | {u_b:12.4f} | {u_a:12.4f} | "
              f"{rel_err:13.5f} | {q_b:10.4f} | {q_a:11.4f}")

    # 3. Escala vertical física (evita que pontos sobre assíntotas não-amortecidas
    #    como omega ~ omega_1 esmaguem a curva inteira contra o eixo horizontal)
    u_static = q0 * max(xi_pos, 0.5 * L)
    if len(u_num_abs) >= 10:
        # Ignora outliers extremos sobre o polo (ex.: |u| >> u_static) ao definir ylim
        non_pole_pts = u_num_abs[u_num_abs <= 10.0 * u_static]
        max_display_pt = float(np.max(non_pole_pts)) if len(non_pole_pts) > 0 else 6.0 * u_static
        u_ymax = max(max_display_pt * 1.15, 6.0 * u_static)
    else:
        u_ymax = max(min(float(np.max(u_num_abs)) * 1.35, 10.0 * u_static), 5.0 * u_static)

    # 4. Curva analítica contínua de alta resolução (sobe suavemente até o topo u_ymax)
    w_max = max(3.5 * w1, float(np.max(freq_num)) * 1.03)
    w_analyt = np.linspace(1.0e-3, w_max, 10000)
    u_analyt, q_analyt = compute_analytical_response(w_analyt, L, c, q0, xi_pos)

    # Quebra a linha apenas na inversão exata de sinal no polo (evita linhas verticais espúrias
    # sem interromper o pico analítico antes da borda superior u_ymax do gráfico)
    cos_grid = np.cos((w_analyt / c) * L)
    pole_break = np.abs(cos_grid) < 5.0e-4
    u_analyt_plot = np.where(pole_break, np.nan, np.abs(u_analyt))
    q_analyt_plot = np.where(pole_break, np.nan, np.abs(q_analyt))

    # 5. Geração do gráfico comparativo (estilo Dominguez Fig. 3.12a)
    plot_flux_only = np.isclose(xi_pos, 0.0, atol=1.0e-6)
    fig, ax = plt.subplots(figsize=(10.5, 6.0))

    node_label = f"Nó {tracked_node}" if tracked_node is not None else "Nó monitorado"
    norm_w_analyt = w_analyt / w1
    norm_w_num = freq_num / w1
    max_norm_w = w_max / w1

    # Desenha todas as frequências naturais ímpares (w/w1 = 1, 3, 5, 7, ...) na faixa exibida
    max_mode_idx = int(np.floor((max_norm_w - 1.0) / 2.0))
    for m in range(max_mode_idx + 1):
        res_ratio = 2 * m + 1
        lbl = 'Ressonâncias analíticas ($\\omega/\\omega_1 = 1, 3, 5, \\dots$)' if m == 0 else None
        ax.axvline(res_ratio, color='#7f7f7f', linestyle=':', linewidth=1.2, alpha=0.8, label=lbl)

    if not plot_flux_only:
        ax.plot(
            norm_w_analyt, u_analyt_plot,
            color='#d62728', linestyle='-', linewidth=2.0, zorder=3,
            label=f'Solução Analítica 1D (${axis_name} = {xi_pos:g}$ m)'
        )
        bem_style = '--' if len(freq_num) > 1 else 'None'
        ax.plot(
            norm_w_num, u_num_abs,
            color='#1f5aa6', linestyle=bem_style, linewidth=1.1,
            marker='o', markersize=4.5, markerfacecolor='white',
            markeredgecolor='#1f5aa6', markeredgewidth=1.3, zorder=4,
            label=f'MEC 3D QUADTHSH ({node_label})'
        )
        ax.set_ylabel('Amplitude do Potencial / Deslocamento $|u|$', fontsize=12)
        ax.set_ylim(0.0, u_ymax)
        y_annot = 0.95 * u_ymax
    else:
        q_ymax = max(q0 * 6.0, 300.0)
        ax.plot(
            norm_w_analyt, q_analyt_plot,
            color='#d62728', linestyle='-', linewidth=2.0, zorder=3,
            label='Fluxo Normal Analítico na Face ($u = 0$)'
        )
        bem_style = '--' if len(freq_num) > 1 else 'None'
        ax.plot(
            norm_w_num, q_num_abs,
            color='#1f5aa6', linestyle=bem_style, linewidth=1.1,
            marker='o', markersize=4.5, markerfacecolor='white',
            markeredgecolor='#1f5aa6', markeredgewidth=1.3, zorder=4,
            label=f'MEC 3D QUADTHSH ({node_label})'
        )
        ax.set_ylabel('Amplitude do Fluxo / Tração $|q|$', fontsize=12)
        ax.set_ylim(0.0, q_ymax)
        y_annot = 0.95 * q_ymax

    # Rótulos discretos no topo de cada linha de ressonância (w1, 3w1, 5w1, ...)
    for m in range(max_mode_idx + 1):
        res_ratio = 2 * m + 1
        mode_txt = '$\\omega_1$' if res_ratio == 1 else f'${res_ratio}\\omega_1$'
        ax.text(
            res_ratio, y_annot, mode_txt,
            color='#444444', fontsize=9.5, va='top', ha='center',
            bbox=dict(boxstyle='round,pad=0.18', facecolor='white', edgecolor='none', alpha=0.85),
            zorder=5,
        )

    ax.set_xlabel('Frequência Normalizada ($\\omega / \\omega_1$)', fontsize=12)
    ax.set_title(
        f'Comparação da Resposta Dinâmica: MEC 3D (QUADTHSH) vs Solução Analítica 1D\n'
        f'Cubo $L={L:g}$ m, $c={c:g}$ m/s, $q_0={q0:g}$ ($\\omega_1 = {w1:.2f}$ rad/s)',
        fontsize=12.5, pad=34
    )
    ax.set_xlim(0.0, max_norm_w)
    ax.grid(True, linestyle='--', alpha=0.5)
    ax.legend(
        fontsize=10.0, loc='lower center', bbox_to_anchor=(0.5, 1.01),
        ncol=3, frameon=True, framealpha=0.95
    )

    plt.tight_layout()
    plt.savefig(output_plot, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f"\nGráfico comparativo salvo com sucesso em '{output_plot}'.")


if __name__ == '__main__':
    main()
