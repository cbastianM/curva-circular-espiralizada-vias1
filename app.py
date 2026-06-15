import math
import pandas as pd
import streamlit as st

st.set_page_config(page_title="Validador - Curva Espiralizada E-C-E", page_icon="🛣️", layout="wide")

# =====================================================================
# FUNCIONES AUXILIARES
# =====================================================================

def dms_to_dd(d, m, s):
    """Convierte grados-minutos-segundos a grados decimales."""
    sign = -1 if d < 0 else 1
    return sign * (abs(d) + m / 60 + s / 3600)


def dd_to_dms_str(dd):
    """Convierte grados decimales a una cadena G° M' S''."""
    sign = "-" if dd < 0 else ""
    dd = abs(dd)
    d = int(dd)
    m_full = (dd - d) * 60
    m = int(m_full)
    s = (m_full - m) * 60
    return f"{sign}{d}\u00b0 {m:02d}' {s:05.2f}\""


def angle_diff(a, b):
    """Diferencia angular mínima entre dos azimuts (0-360)."""
    d = abs(a - b) % 360
    return min(d, 360 - d)


def parse_abscisa(text):
    """Convierte 'K1+296.299', '1+296.299' o '1296.299' a metros (float).
    Devuelve None si no se puede interpretar."""
    if text is None:
        return None
    t = str(text).strip().upper().replace(",", ".").replace(" ", "")
    if t == "":
        return None
    t = t.replace("K", "")
    try:
        if "+" in t:
            k, r = t.split("+")
            k = k if k not in ("", "-") else "0"
            return float(k) * 1000 + float(r)
        return float(t)
    except ValueError:
        return None


def format_abscisa_hint():
    return "Formato: K#+###.### (ej. K1+296.299)"


def angle_inputs(label, key):
    """Crea tres number_input (grados, minutos, segundos) y devuelve el
    valor en grados decimales. Reutilizable en varias pestañas."""
    c1, c2, c3 = st.columns(3)
    d = c1.number_input(f"{label} - grados", value=0, step=1, key=f"{key}_d")
    m = c2.number_input(f"{label} - minutos", value=0, min_value=0, max_value=59, step=1, key=f"{key}_m")
    s = c3.number_input(f"{label} - segundos", value=0.0, min_value=0.0, max_value=59.999, step=0.01, format="%.2f", key=f"{key}_s")
    return dms_to_dd(d, m, s)


def spiral_xy(l, Rc, Le):
    """Coordenadas (x, y) de un punto de la clotoide a una distancia l
    desde TE (o desde ET para la espiral de salida), con los dos
    primeros términos de las series de la clotoide."""
    if Le <= 0 or Rc <= 0:
        return 0.0, 0.0, 0.0
    theta = (l ** 2) / (2 * Rc * Le)  # radianes
    x = l * (1 - theta ** 2 / 10 + theta ** 4 / 216)
    y = l * (theta / 3 - theta ** 3 / 42 + theta ** 5 / 1320)
    return x, y, theta


def spiral_deflection_deg(l, Rc, Le):
    """Ángulo de deflexión (en grados) desde el punto inicial de la
    espiral (TE o ET) hasta el punto a distancia l sobre la espiral."""
    if l <= 0:
        return 0.0
    x, y, _ = spiral_xy(l, Rc, Le)
    if x == 0 and y == 0:
        return 0.0
    return math.degrees(math.atan2(y, x))


def circular_deflection_deg(l, Rc):
    """Ángulo de deflexión (en grados) para un punto a longitud de
    arco l desde el inicio de la curva circular (EC)."""
    if Rc <= 0:
        return 0.0
    return math.degrees(l / (2 * Rc))


def compute_elements(Rc, theta_e_deg, delta_c_deg):
    """Calcula todos los elementos geométricos de la curva E-C-E a
    partir de Rc, theta_e (grados) y delta_c (grados)."""
    theta_e = math.radians(theta_e_deg)
    Le = 2 * Rc * theta_e
    xc, yc, _ = spiral_xy(Le, Rc, Le)
    k = xc - Rc * math.sin(theta_e)
    p = yc - Rc * (1 - math.cos(theta_e))
    delta_deg = delta_c_deg + 2 * theta_e_deg
    delta_rad = math.radians(delta_deg)
    Lc = Rc * math.radians(delta_c_deg)
    if theta_e != 0:
        Tl = xc - yc / math.tan(theta_e)
        Tc = yc / math.sin(theta_e)
    else:
        Tl = 0.0
        Tc = 0.0
    T = k + (Rc + p) * math.tan(delta_rad / 2)
    E = (Rc + p) / math.cos(delta_rad / 2) - Rc
    K_param = math.sqrt(Rc * Le) if Rc > 0 and Le > 0 else 0.0
    CLe = math.sqrt(xc ** 2 + yc ** 2)
    return dict(
        Le=Le, xc=xc, yc=yc, k=k, p=p, delta=delta_deg, delta_c=delta_c_deg,
        theta_e=theta_e_deg, Lc=Lc, Tl=Tl, Tc=Tc, T=T, E=E, Rc=Rc,
        K=K_param, CLe=CLe,
    )


def compute_TE(ref_tipo, ref_val_m, el):
    Le, Lc, T = el["Le"], el["Lc"], el["T"]
    if ref_tipo == "TE":
        return ref_val_m
    if ref_tipo == "PI":
        return ref_val_m - T
    if ref_tipo == "EC":
        return ref_val_m - Le
    if ref_tipo == "CE":
        return ref_val_m - Lc - Le
    if ref_tipo == "ET":
        return ref_val_m - (2 * Le + Lc)
    return None


# Tabla 3.21 - Variación de la aceleración centrífuga (INVIAS 2008)
J_TABLE = [
    (20, 0.7), (30, 0.7), (40, 0.7), (50, 0.7), (60, 0.7), (70, 0.7),
    (80, 0.6), (90, 0.6), (100, 0.5), (110, 0.5), (120, 0.4), (130, 0.4),
]


def get_j(vch):
    """Coeficiente j (variación de la aceleración centrífuga) según Vch,
    interpolando linealmente la Tabla 3.21."""
    pts = J_TABLE
    if vch <= pts[0][0]:
        return pts[0][1]
    if vch >= pts[-1][0]:
        return pts[-1][1]
    for (v1, j1), (v2, j2) in zip(pts, pts[1:]):
        if v1 <= vch <= v2:
            if v2 == v1:
                return j1
            t = (vch - v1) / (v2 - v1)
            return j1 + t * (j2 - j1)
    return pts[-1][1]


def le_criterios(Rc, Vch, e_pct):
    """Calcula los límites de Le según los criterios adicionales de la
    guía de fórmulas (Smirnoff, Shortt, Burnett, percepción, estética,
    parámetro de la espiral) y el criterio Lc_min = 0.556*Vch para
    distinguir E-C-E de E-E."""
    j = get_j(Vch)
    ec = e_pct / 100.0
    return dict(
        smirnoff=(Vch / (46.656 * j)) * (Vch ** 2 / Rc - 127 * ec),
        shortt=(Vch ** 3) / (46.656 * j * Rc),
        burnett=(Vch ** 3) / (28 * Rc),
        percepcion=math.sqrt(6 * Rc),
        estetica=Rc / 9,
        parametro_max=1.21 * Rc,
        lc_min_tipo=0.556 * Vch,
        j=j,
    )


# =====================================================================
# DATOS DE LOS GRUPOS (tomados de la guía de práctica)
# =====================================================================

def dms(d, m, s):
    return dms_to_dd(d, m, s)


GRUPOS = {
    "Grupo 1 - María Victoria Flórez": dict(
        az=dms(19, 0, 0), theta_e=dms(7, 50, 0.27), delta_c=dms(15, 49, 59.47),
        R=128.0, Vch=50.0, e=7.0, ref_tipo="TE", ref_val="K1+296.299"),
    "Grupo 2 - Alejandro Martínez": dict(
        az=dms(18, 30, 0), theta_e=dms(7, 50, 0.27), delta_c=dms(15, 19, 59.47),
        R=128.0, Vch=50.0, e=7.0, ref_tipo="PI", ref_val="K1+315"),
    "Grupo 3 - Annie Vellojín": dict(
        az=dms(18, 0, 0), theta_e=dms(7, 42, 46.42), delta_c=dms(14, 34, 27.17),
        R=130.0, Vch=50.0, e=7.0, ref_tipo="ET", ref_val="K1+386.155"),
    "Grupo 4 - Víctor Buelvas": dict(
        az=dms(19, 0, 0), theta_e=dms(7, 50, 0.27), delta_c=dms(15, 49, 59.47),
        R=128.0, Vch=50.0, e=7.0, ref_tipo="TE", ref_val="K1+331.299"),
    "Grupo 5 - Eyleen Mancilla": dict(
        az=dms(17, 30, 0), theta_e=dms(7, 42, 46.42), delta_c=dms(14, 34, 27.17),
        R=130.0, Vch=50.0, e=7.0, ref_tipo="CE", ref_val="K1+360.632"),
    "Grupo 6 - Dayanna Martínez": dict(
        az=dms(18, 30, 0), theta_e=dms(7, 50, 0.27), delta_c=dms(15, 19, 59.47),
        R=128.0, Vch=50.0, e=7.0, ref_tipo="EC", ref_val="K1+296.903"),
    "Grupo 7 - Andrés Arrieta": dict(
        az=dms(17, 30, 0), theta_e=dms(7, 42, 46.42), delta_c=dms(14, 34, 27.17),
        R=130.0, Vch=50.0, e=7.0, ref_tipo="TE", ref_val="K1+292.572"),
    "Grupo 8 - Valeria Bedoya": dict(
        az=dms(18, 30, 0), theta_e=dms(7, 50, 0.27), delta_c=dms(15, 19, 59.47),
        R=128.0, Vch=50.0, e=7.0, ref_tipo="CE", ref_val="K1+331.149"),
    "Grupo 9 - Juan Doria": dict(
        az=dms(18, 0, 0), theta_e=dms(7, 42, 46.42), delta_c=dms(14, 34, 27.17),
        R=130.0, Vch=50.0, e=7.0, ref_tipo="TE", ref_val="K1+281.962"),
    "Grupo 10 - Kethy Suárez": dict(
        az=dms(19, 0, 0), theta_e=dms(7, 50, 0.27), delta_c=dms(15, 49, 59.47),
        R=128.0, Vch=50.0, e=7.0, ref_tipo="CE", ref_val="K1+366.661"),
    "Grupo 11 - Carlos Aguas": dict(
        az=dms(17, 30, 0), theta_e=dms(7, 42, 46.42), delta_c=dms(14, 34, 27.17),
        R=130.0, Vch=50.0, e=7.0, ref_tipo="ET", ref_val="K1+395.632"),
}

REF_NOMBRES = {"TE": "TE (Tangente-Espiral)", "PI": "PI (Punto de Intersección)",
               "EC": "EC (Espiral-Circular)", "CE": "CE (Circular-Espiral)",
               "ET": "ET (Espiral-Tangente)"}

# =====================================================================
# ESTADO GLOBAL
# =====================================================================

if "resultados" not in st.session_state:
    st.session_state.resultados = {}


def registrar(key, status):
    st.session_state.resultados[key] = status


def feedback(diff, tol, label):
    """Muestra ✅ / ⚠️ / ❌ según la diferencia, sin revelar el valor esperado."""
    if diff <= tol:
        st.success(f"✅ **{label}**: correcto.")
        return "ok"
    elif diff <= tol * 10:
        st.warning(f"⚠️ **{label}**: muy cerca, pero fuera de la tolerancia. "
                   f"Revisa decimales / redondeos intermedios.")
        return "close"
    else:
        st.error(f"❌ **{label}**: no coincide con lo esperado. Revisa la fórmula o el cálculo.")
        return "wrong"


def check_dist(student_val, expected_val, tol, label, key):
    if student_val is None:
        registrar(key, None)
        return
    diff = abs(student_val - expected_val)
    registrar(key, feedback(diff, tol, label))


def check_angle(student_val, expected_val, tol_deg, label, key, wrap=False):
    if student_val is None:
        registrar(key, None)
        return
    diff = angle_diff(student_val, expected_val) if wrap else abs(student_val - expected_val)
    registrar(key, feedback(diff, tol_deg, label))


# =====================================================================
# ENCABEZADO
# =====================================================================

st.title("🛣️ Validador - Práctica de Curva Espiralizada (E-C-E)")
st.caption("Basado en la Guía de Práctica: Curva Espiralizada en Vías - Vías 1, "
           "Universidad de Sucre (2026-1)")

with st.expander("ℹ️ Cómo funciona esta herramienta (leer antes de usar)", expanded=False):
    st.markdown("""
Esta aplicación **no calcula ni te entrega los resultados** de tu curva. Su único
trabajo es decirte, sección por sección, si los valores que **tú ya calculaste**
son correctos, casi correctos o incorrectos — para que llegues a la práctica con
tus cálculos verificados.

**Fórmulas utilizadas** (clotoide de Euler, notación de Cárdenas Grisales / INVIAS):

- θₑ = Le / (2·Rc)  →  Le = 2·Rc·θₑ
- Xc = Le·(1 − θₑ²/10 + θₑ⁴/216)
- Yc = Le·(θₑ/3 − θₑ³/42 + θₑ⁵/1320)
- k = Xc − Rc·sen(θₑ)  ;  p = Yc − Rc·(1 − cos θₑ)
- Δ = Δc + 2θₑ
- Lc = Rc·Δc (Δc en radianes)
- Tl = Xc − Yc/tan(θₑ)   (tangente larga)
- Tc = Yc/sen(θₑ)        (tangente corta)
- T (tangente TE-PI) = k + (Rc+p)·tan(Δ/2)
- E (externa) = (Rc+p)/cos(Δ/2) − Rc
- Deflexión en un punto de la espiral a longitud *l* desde su origen:
  δ = atan2(y(l), x(l))
- Deflexión en un punto de la curva circular a longitud de arco *l* desde EC:
  δ = l / (2·Rc)
- K (parámetro de la espiral) = √(Rc·Le)
- CLe (cuerda larga de la espiral) = √(Xc² + Yc²)

**Criterios adicionales para Le** (guía de fórmulas Espiral/Peralte/Sobreancho):

- Smirnoff: Le ≥ (Vch/(46.656·j))·(Vch²/Rc − 127·e_c)
- Shortt: Le ≥ Vch³/(46.656·j·Rc)
- Burnett: Le ≥ Vch³/(28·Rc)
- De percepción: Le ≥ √(6·Rc)
- De estética: Le ≥ Rc/9
- Parámetro de la espiral: Le ≤ 1.21·Rc
- Para distinguir E-C-E de E-E: Lc_mín = 0.556·Vch; si Lc > Lc_mín ⟹ E-C-E

donde *j* es el coeficiente de variación de la aceleración centrífuga
(Tabla 3.21 INVIAS, interpolado según Vch) y *e_c* es el peralte en decimal (e%/100).

**Supuestos que hace la app** (si tu docente usa una convención distinta, dime y
ajustamos):

- **PM** = punto medio del arco circular = EC + Lc/2.
- El **azimut de salida** se valida contra **AZ_entrada ± Δ** (se acepta el
  sentido — derecha o izquierda — que más se aproxime a tu valor).
- La **espiral de salida** se replantea desde **ET hacia CE** (igual que la
  espiral de entrada, pero en sentido contrario), tal como indica el numeral 8
  del procedimiento de campo.
- Para Le se verifica además que esté dentro del rango [Lmín, Lmáx] de INVIAS:
  Lmín = 0.0178·V³/R, Lmáx = √(24·R).
""")

# =====================================================================
# DATOS DE PARTIDA
# =====================================================================

st.header("📋 1. Datos de partida")

col1, col2 = st.columns([2, 1])
with col1:
    grupo_sel = st.selectbox(
        "Selecciona tu grupo (autocompleta Az, θₑ, Δc, R, Vch, e% y el punto de referencia)",
        ["Personalizado"] + list(GRUPOS.keys()),
    )

if grupo_sel != "Personalizado":
    g = GRUPOS[grupo_sel]
    az_entrada = g["az"]
    theta_e_deg = g["theta_e"]
    delta_c_deg = g["delta_c"]
    Rc = g["R"]
    Vch = g["Vch"]
    e_pct = g["e"]
    ref_tipo = g["ref_tipo"]
    ref_val_text_default = g["ref_val"]
    ref_val_text = ref_val_text_default
else:
    st.markdown("Ingresa manualmente los datos suministrados en tu enunciado:")
    cA, cB, cC = st.columns(3)
    with cA:
        az_d = st.number_input("Azimut entrada - grados", value=18, step=1, key="custom_az_d")
        az_m = st.number_input("Azimut entrada - minutos", value=0, min_value=0, max_value=59, step=1, key="custom_az_m")
        az_s = st.number_input("Azimut entrada - segundos", value=0.0, min_value=0.0, max_value=59.999, step=0.01, format="%.2f", key="custom_az_s")
        az_entrada = dms_to_dd(az_d, az_m, az_s)
    with cB:
        th_d = st.number_input("θe - grados", value=7, step=1, key="custom_th_d")
        th_m = st.number_input("θe - minutos", value=50, min_value=0, max_value=59, step=1, key="custom_th_m")
        th_s = st.number_input("θe - segundos", value=0.27, min_value=0.0, max_value=59.999, step=0.01, format="%.2f", key="custom_th_s")
        theta_e_deg = dms_to_dd(th_d, th_m, th_s)
    with cC:
        dc_d = st.number_input("Δc - grados", value=15, step=1, key="custom_dc_d")
        dc_m = st.number_input("Δc - minutos", value=49, min_value=0, max_value=59, step=1, key="custom_dc_m")
        dc_s = st.number_input("Δc - segundos", value=59.47, min_value=0.0, max_value=59.999, step=0.01, format="%.2f", key="custom_dc_s")
        delta_c_deg = dms_to_dd(dc_d, dc_m, dc_s)

    cD, cE, cF, cG = st.columns(4)
    with cD:
        Rc = st.number_input("Radio Rc (m)", value=128.0, step=1.0, format="%.2f")
    with cE:
        Vch = st.number_input("Velocidad Vch (km/h)", value=50.0, step=5.0, format="%.1f")
    with cF:
        e_pct = st.number_input("Peralte e (%)", value=7.0, step=0.5, format="%.1f")
    with cG:
        ref_tipo = st.selectbox("Punto de referencia dado", ["TE", "PI", "EC", "CE", "ET"])
    ref_val_text = st.text_input(f"Abscisa del {ref_tipo}", value="K1+296.299",
                                  help=format_abscisa_hint())
    ref_val_text_default = ref_val_text

# Tabla con los datos cargados (estos son DATOS DEL ENUNCIADO, no resultados)
st.markdown("**Datos cargados / ingresados** (estos son los datos del enunciado, no resultados):")
df_datos = pd.DataFrame({
    "Dato": ["Azimut tangente de entrada", "θe (ángulo de la espiral)",
             "Δc (ángulo central circular)", "Radio Rc", "Velocidad Vch",
             "Peralte e", f"Abscisa de referencia ({REF_NOMBRES[ref_tipo]})"],
    "Valor": [dd_to_dms_str(az_entrada), dd_to_dms_str(theta_e_deg),
              dd_to_dms_str(delta_c_deg), f"{Rc:.2f} m", f"{Vch:.1f} km/h",
              f"{e_pct:.1f} %", ref_val_text_default],
})
st.dataframe(df_datos, hide_index=True, use_container_width=True)

st.markdown("---")
col3, col4 = st.columns(2)
with col3:
    intervalo = st.selectbox(
        "Intervalo de abscisas redondas para el replanteo (sección e)",
        [5, 10, 20], index=1,
    )
with col4:
    tolerancia = st.select_slider(
        "Nivel de tolerancia de la validación",
        options=["Estricta", "Normal", "Flexible"], value="Normal",
    )

TOL = {
    "Estricta": dict(dist=0.005, ang_arcsec=3),
    "Normal": dict(dist=0.01, ang_arcsec=10),
    "Flexible": dict(dist=0.05, ang_arcsec=30),
}[tolerancia]
DIST_TOL = TOL["dist"]
ANG_TOL = TOL["ang_arcsec"] / 3600.0  # en grados

# ---------------------------------------------------------------
# Cálculos internos de referencia (NO se muestran al estudiante)
# ---------------------------------------------------------------
ref_val_m = parse_abscisa(ref_val_text)
elements = compute_elements(Rc, theta_e_deg, delta_c_deg)
crit = le_criterios(Rc, Vch, e_pct)

TE_gt = compute_TE(ref_tipo, ref_val_m, elements) if ref_val_m is not None else None
if TE_gt is not None:
    EC_gt = TE_gt + elements["Le"]
    CE_gt = EC_gt + elements["Lc"]
    ET_gt = CE_gt + elements["Le"]
    PM_gt = EC_gt + elements["Lc"] / 2
    PI_gt = TE_gt + elements["T"]
else:
    EC_gt = CE_gt = ET_gt = PM_gt = PI_gt = None

az_salida_gt_1 = (az_entrada + elements["delta"]) % 360
az_salida_gt_2 = (az_entrada - elements["delta"]) % 360

st.success("Datos de partida listos. Usa las pestañas de abajo para validar cada parte "
           "de tu procedimiento de oficina (numeral 4 de la guía).")

# =====================================================================
# PESTAÑAS DE VALIDACIÓN
# =====================================================================

tab_a, tab_b, tab_c, tab_d, tab_e, tab_resumen = st.tabs([
    "a) Le y tipo de curva", "b) Ángulos", "c) Puntos de interés",
    "d) Elementos de la curva", "e) Deflexiones", "✅ Resumen",
])

# ---------------------------------------------------------------
# a) Le y tipo de curva
# ---------------------------------------------------------------
with tab_a:
    st.subheader("a) Longitud de espiral (Le) y tipo de curva")
    st.markdown(
        "Ingresa la **Le** que calculaste (recuerda redondearla al múltiplo de 5 "
        "más cercano, hacia el límite inferior del rango) y el **tipo de curva** "
        "que determinaste."
    )

    c1, c2 = st.columns(2)
    with c1:
        le_input = st.number_input("Le calculada (m)", min_value=0.0, step=0.001,
                                    format="%.3f", key="le_input")
    with c2:
        tipo_input = st.selectbox(
            "Tipo de curva determinado",
            ["E-C-E (Espiral - Circular - Espiral)",
             "E-E (Espiral - Espiral, sin tramo circular)"],
            key="tipo_input",
        )
    tipo_student = "E-C-E" if tipo_input.startswith("E-C-E") else "E-E"

    if st.button("Validar sección a)", key="btn_a"):
        # 1) Le coherente con θe y Rc dados
        check_dist(le_input, elements["Le"], DIST_TOL,
                   "Le coherente con θe y Rc (Le = 2·Rc·θe)", "le_formula")

        # 2) Le múltiplo de 5
        if le_input is not None:
            resto = round(le_input, 3) % 5
            if min(resto, 5 - resto) < 1e-3:
                st.success("✅ **Le es múltiplo de 5**, como exige el criterio de redondeo.")
                registrar("le_mult5", "ok")
            else:
                st.error("❌ **Le no es múltiplo de 5**. Recuerda redondear al múltiplo de 5 "
                         "más cercano hacia el límite inferior del rango.")
                registrar("le_mult5", "wrong")

        # 3) Le dentro del rango Lmin - Lmax (criterio INVIAS por velocidad)
        Lmin = 0.0178 * Vch ** 3 / Rc
        Lmax = math.sqrt(24 * Rc)
        if le_input is not None:
            if Lmin <= le_input <= Lmax:
                st.success("✅ **Le está dentro del rango permitido** [Lmín, Lmáx] "
                           "según el criterio de velocidad de diseño (INVIAS).")
                registrar("le_rango", "ok")
            else:
                st.error("❌ **Le está fuera del rango permitido** [Lmín, Lmáx] "
                         "según el criterio de velocidad de diseño (INVIAS). "
                         "Revisa las fórmulas Lmín = 0.0178·V³/R y Lmáx = √(24·R).")
                registrar("le_rango", "wrong")

        # 4) Tipo de curva
        tipo_gt = "E-C-E" if elements["delta_c"] > 1e-6 else "E-E"
        if tipo_student == tipo_gt:
            st.success("✅ **Tipo de curva: correcto.**")
            registrar("tipo", "ok")
        else:
            st.error("❌ **Tipo de curva incorrecto.** Revisa la relación entre Δ y 2θe "
                     "(Δc = Δ − 2θe, ¿es positivo, cero o negativo?).")
            registrar("tipo", "wrong")

    st.markdown("---")
    with st.expander("🔎 Criterios adicionales para Le (Smirnoff, Shortt, Burnett, "
                      "percepción, estética, parámetro de la espiral)"):
        st.markdown(
            "Estos criterios (de la guía de fórmulas de espiral/peralte/sobreancho) "
            "imponen longitudes mínimas — o, en el caso del parámetro de la espiral, "
            "una longitud **máxima** — para Le, en función de **Vch**, **Rc** y el "
            "peralte **e%** (datos del enunciado). Calcula cada valor y valídalo aquí; "
            "luego revisa si tu Le elegida (sección de arriba) cumple cada uno."
        )
        st.markdown(
            "- Smirnoff: $L_e \\geq \\dfrac{V_{ch}}{46.656\\,j}\\left(\\dfrac{V_{ch}^2}{R_c} "
            "- 127\\,e_c\\right)$\n"
            "- Shortt: $L_e \\geq \\dfrac{V_{ch}^3}{46.656\\,j\\,R_c}$\n"
            "- Burnett: $L_e \\geq \\dfrac{V_{ch}^3}{28\\,R_c}$\n"
            "- De percepción: $L_e \\geq \\sqrt{6\\,R_c}$\n"
            "- De estética: $L_e \\geq \\dfrac{R_c}{9}$\n"
            "- Parámetro de la espiral: $L_e \\leq 1.21\\,R_c$ "
            "(equivalente a $K=\\sqrt{R_c\\,L_e} \\leq 1.21\\,R_c$)\n\n"
            "donde *j* es el coeficiente de variación de la aceleración centrífuga "
            "(Tabla 3.21, según Vch) y *e_c* es el peralte en decimal (e%/100)."
        )

        st.markdown("**1) Valores que calculaste para cada criterio (en metros):**")
        cc1, cc2, cc3 = st.columns(3)
        with cc1:
            v_smirnoff = st.number_input("Lmín — Smirnoff", step=0.01, format="%.2f", key="crit_smirnoff")
            v_shortt = st.number_input("Lmín — Shortt", step=0.01, format="%.2f", key="crit_shortt")
        with cc2:
            v_burnett = st.number_input("Lmín — Burnett", step=0.01, format="%.2f", key="crit_burnett")
            v_percep = st.number_input("Lmín — percepción", step=0.01, format="%.2f", key="crit_percep")
        with cc3:
            v_estet = st.number_input("Lmín — estética", step=0.01, format="%.2f", key="crit_estet")
            v_param = st.number_input("Lmáx — parámetro (1.21·Rc)", step=0.01, format="%.2f", key="crit_param")

        st.markdown("**2) Criterio para distinguir E-C-E de E-E** "
                     "($L_{c,min} = 0.556\\,V_{ch}$; si $L_c > L_{c,min}$ ⟹ E-C-E):")
        v_lcmin = st.number_input("Lc mínimo (0.556·Vch) que calculaste (m)",
                                   step=0.01, format="%.2f", key="crit_lcmin")

        if st.button("Validar criterios adicionales", key="btn_crit"):
            check_dist(v_smirnoff, crit["smirnoff"], DIST_TOL, "Lmín criterio de Smirnoff", "crit_smirnoff")
            check_dist(v_shortt, crit["shortt"], DIST_TOL, "Lmín criterio de Shortt", "crit_shortt")
            check_dist(v_burnett, crit["burnett"], DIST_TOL, "Lmín criterio de Burnett", "crit_burnett")
            check_dist(v_percep, crit["percepcion"], DIST_TOL, "Lmín criterio de percepción", "crit_percep")
            check_dist(v_estet, crit["estetica"], DIST_TOL, "Lmín criterio de estética", "crit_estet")
            check_dist(v_param, crit["parametro_max"], DIST_TOL,
                       "Lmáx criterio del parámetro de la espiral (1.21·Rc)", "crit_param")
            check_dist(v_lcmin, crit["lc_min_tipo"], DIST_TOL,
                       "Lc mínimo (0.556·Vch) para distinguir E-C-E de E-E", "crit_lcmin")

            st.markdown("**3) ¿Tu Le elegida cumple cada criterio?**")
            checks2 = [
                ("Smirnoff", crit["smirnoff"], "min"),
                ("Shortt", crit["shortt"], "min"),
                ("Burnett", crit["burnett"], "min"),
                ("Percepción", crit["percepcion"], "min"),
                ("Estética", crit["estetica"], "min"),
                ("Parámetro de la espiral (Le ≤ 1.21·Rc)", crit["parametro_max"], "max"),
            ]
            for nombre, lim, tipo_lim in checks2:
                cumple = (le_input >= lim - DIST_TOL) if tipo_lim == "min" else (le_input <= lim + DIST_TOL)
                if cumple:
                    st.success(f"✅ Tu Le cumple el criterio de **{nombre}**.")
                    registrar(f"le_cumple_{nombre}", "ok")
                else:
                    st.error(f"❌ Tu Le **no** cumple el criterio de **{nombre}**. "
                             f"Revisa tu cálculo de Le o el de este criterio.")
                    registrar(f"le_cumple_{nombre}", "wrong")

            # Cruce con el criterio Lc vs Lc_min para el tipo de curva
            tipo_gt2 = "E-C-E" if elements["Lc"] > crit["lc_min_tipo"] else "E-E"
            if tipo_student == tipo_gt2:
                st.success("✅ El tipo de curva que determinaste también es coherente "
                           "con el criterio Lc vs Lc_mín.")
                registrar("tipo_criterio2", "ok")
            else:
                st.error("❌ Según el criterio Lc vs Lc_mín (= 0.556·Vch), el tipo de "
                         "curva no es coherente con lo que determinaste arriba. "
                         "Revisa Lc y Lc_mín.")
                registrar("tipo_criterio2", "wrong")

# ---------------------------------------------------------------
# b) Ángulos
# ---------------------------------------------------------------
with tab_b:
    st.subheader("b) Ángulos de la curva")
    st.markdown("Ingresa los ángulos identificados/calculados (formato grados, minutos, segundos).")

    az_in = angle_inputs("Azimut de entrada (AZ)", "ang_az_in")
    theta_in = angle_inputs("Ángulo de la espiral (θe)", "ang_theta")
    deltac_in = angle_inputs("Ángulo central de la curva circular (Δc)", "ang_deltac")
    delta_in = angle_inputs("Ángulo de deflexión total (Δ)", "ang_delta")
    az_out_in = angle_inputs("Azimut de salida (AZ')", "ang_az_out")

    if st.button("Validar sección b)", key="btn_b"):
        check_angle(az_in, az_entrada, ANG_TOL, "Azimut de entrada", "ang_az_in", wrap=True)
        check_angle(theta_in, theta_e_deg, ANG_TOL, "Ángulo de la espiral θe", "ang_theta")
        check_angle(deltac_in, delta_c_deg, ANG_TOL, "Ángulo central Δc", "ang_deltac")
        check_angle(delta_in, elements["delta"], ANG_TOL, "Ángulo de deflexión total Δ (Δ = Δc + 2θe)", "ang_delta")

        if az_out_in is not None:
            d1 = angle_diff(az_out_in, az_salida_gt_1)
            d2 = angle_diff(az_out_in, az_salida_gt_2)
            diff = min(d1, d2)
            registrar("ang_az_out", feedback(diff, ANG_TOL, "Azimut de salida (AZ = AZ_entrada ± Δ)"))

# ---------------------------------------------------------------
# c) Puntos de interés
# ---------------------------------------------------------------
with tab_c:
    st.subheader("c) Puntos de interés (TE, EC, PM, CE, ET)")
    if TE_gt is None:
        st.error("No se pudo interpretar la abscisa de referencia ingresada en "
                 "'Datos de partida'. Revisa el formato (K#+###.###).")
    else:
        st.markdown(f"Ingresa las abscisas de cada punto en formato `K#+###.###`. "
                     f"({format_abscisa_hint()})")

        c1, c2, c3, c4, c5 = st.columns(5)
        te_in = c1.text_input("TE", key="absc_te")
        ec_in = c2.text_input("EC", key="absc_ec")
        pm_in = c3.text_input("PM", key="absc_pm")
        ce_in = c4.text_input("CE", key="absc_ce")
        et_in = c5.text_input("ET", key="absc_et")

        if st.button("Validar sección c)", key="btn_c"):
            puntos = [("TE", te_in, TE_gt, "absc_te"),
                      ("EC", ec_in, EC_gt, "absc_ec"),
                      ("PM", pm_in, PM_gt, "absc_pm"),
                      ("CE", ce_in, CE_gt, "absc_ce"),
                      ("ET", et_in, ET_gt, "absc_et")]
            for label, val, gt, key in puntos:
                parsed = parse_abscisa(val)
                if parsed is None:
                    st.warning(f"⚠️ **{label}**: no se pudo interpretar el valor ingresado. "
                               f"Usa el formato K#+###.###")
                    registrar(key, None)
                    continue
                check_dist(parsed, gt, DIST_TOL, f"Abscisa {label}", key)

# ---------------------------------------------------------------
# d) Elementos de la curva
# ---------------------------------------------------------------
with tab_d:
    st.subheader("d) Elementos de la curva E-C-E")
    st.markdown("Ingresa los elementos geométricos que calculaste, en **metros**.")

    elem_labels = [
        ("d_Le", "Le (longitud de la espiral)", "Le"),
        ("d_Lc", "Lc (longitud de la curva circular)", "Lc"),
        ("d_xc", "Xc", "xc"),
        ("d_yc", "Yc", "yc"),
        ("d_k", "k (abscisa del PC desplazado)", "k"),
        ("d_p", "p (disloque)", "p"),
        ("d_Tl", "Tl (tangente larga)", "Tl"),
        ("d_Tc", "Tc (tangente corta)", "Tc"),
        ("d_T", "Te / T (tangente total TE-PI)", "T"),
        ("d_E", "E (externa)", "E"),
        ("d_K", "K (parámetro de la espiral, K=√(Rc·Le))", "K"),
        ("d_CLe", "CLe (cuerda larga de la espiral, CLe=√(Xc²+Yc²))", "CLe"),
    ]

    cols = st.columns(2)
    inputs_d = {}
    for i, (key, label, _) in enumerate(elem_labels):
        with cols[i % 2]:
            inputs_d[key] = st.number_input(f"{label} (m)", step=0.001, format="%.3f", key=key)

    if st.button("Validar sección d)", key="btn_d"):
        for key, label, gt_key in elem_labels:
            check_dist(inputs_d[key], elements[gt_key], DIST_TOL, label, key)

    st.markdown("---")
    with st.expander("🔎 Comprobación de un punto cualquiera de la espiral "
                      "(θp, xp, yp, φp)"):
        st.markdown(
            "Si en tu informe necesitas reportar las coordenadas y el ángulo de "
            "deflexión de **cualquier punto** sobre la espiral de entrada, a una "
            "distancia **Lp** desde TE (0 < Lp ≤ Le), ingresa Lp y lo que calculaste "
            "para ese punto usando:"
        )
        st.markdown(
            "- $\\theta_p = \\left(\\dfrac{L_p}{L_e}\\right)^2 \\theta_e$  (en radianes)\n"
            "- $x_p = L_p\\left(1 - \\dfrac{\\theta_p^2}{10} + \\dfrac{\\theta_p^4}{216}\\right)$\n"
            "- $y_p = L_p\\left(\\dfrac{\\theta_p}{3} - \\dfrac{\\theta_p^3}{42} + "
            "\\dfrac{\\theta_p^5}{1320}\\right)$\n"
            "- $\\varphi_p = \\tan^{-1}\\left(\\dfrac{y_p}{x_p}\\right)$  (deflexión hasta ese punto)"
        )

        Lp = st.number_input("Lp: distancia desde TE hasta el punto (m)",
                              min_value=0.0, step=0.1, format="%.2f", key="lp_point")

        cpa, cpb = st.columns(2)
        with cpa:
            thetap_in = angle_inputs("θp calculado", "lp_theta")
            xp_in = st.number_input("xp calculado (m)", step=0.001, format="%.3f", key="lp_x")
        with cpb:
            phip_in = angle_inputs("φp calculado", "lp_phi")
            yp_in = st.number_input("yp calculado (m)", step=0.001, format="%.3f", key="lp_y")

        if st.button("Validar punto", key="btn_point"):
            if Lp <= 0 or Lp > elements["Le"] + DIST_TOL:
                st.error("❌ **Lp** debe ser mayor que 0 y menor o igual que Le.")
            else:
                xp_gt, yp_gt, theta_gt = spiral_xy(Lp, Rc, elements["Le"])
                theta_gt_deg = math.degrees(theta_gt)
                phi_gt = spiral_deflection_deg(Lp, Rc, elements["Le"])
                check_angle(thetap_in, theta_gt_deg, ANG_TOL, "θp (ángulo de la espiral en Lp)", "lp_theta")
                check_dist(xp_in, xp_gt, DIST_TOL, "xp", "lp_x")
                check_dist(yp_in, yp_gt, DIST_TOL, "yp", "lp_y")
                check_angle(phip_in, phi_gt, ANG_TOL, "φp (deflexión hasta el punto)", "lp_phi")

# ---------------------------------------------------------------
# e) Deflexiones
# ---------------------------------------------------------------
with tab_e:
    st.subheader("e) Tabla de deflexiones (replanteo)")

    if TE_gt is None:
        st.error("No se pudo interpretar la abscisa de referencia. Corrige los "
                 "'Datos de partida' antes de continuar.")
    else:
        st.markdown(f"""
Ingresa las abscisas (`K#+###.###`) y el ángulo de deflexión (grados, minutos,
segundos) para cada tramo. Incluye los puntos límite del tramo y las abscisas
redondas cada **{intervalo} m**, tal como se haría en el campo (numeral 5 de la guía).
""")

        def empty_df(n=6):
            return pd.DataFrame({
                "Abscisa": ["" for _ in range(n)],
                "Grados": [0] * n,
                "Minutos": [0] * n,
                "Segundos": [0.0] * n,
            })

        st.markdown("**① Espiral de entrada (TE → EC)** — deflexiones medidas desde TE")
        df_esp1 = st.data_editor(empty_df(), num_rows="dynamic", key="df_esp1", use_container_width=True)

        st.markdown("**② Curva circular (EC → CE)** — deflexiones medidas desde EC")
        df_circ = st.data_editor(empty_df(), num_rows="dynamic", key="df_circ", use_container_width=True)

        st.markdown("**③ Espiral de salida (CE → ET)** — deflexiones medidas desde ET")
        df_esp2 = st.data_editor(empty_df(), num_rows="dynamic", key="df_esp2", use_container_width=True)

        def validar_tramo(df, tipo, p_inicio, p_fin, Rc, Le):
            n_filas = 0
            n_validas = 0
            mensajes = []
            abscisas_validas = []
            for idx, row in df.iterrows():
                absc_text = row.get("Abscisa", "")
                if absc_text is None or str(absc_text).strip() == "":
                    continue
                n_filas += 1
                a = parse_abscisa(absc_text)
                if a is None:
                    mensajes.append(("error", f"Fila {idx + 1}: no se pudo interpretar "
                                                f"la abscisa '{absc_text}'."))
                    continue
                if a < p_inicio - DIST_TOL or a > p_fin + DIST_TOL:
                    mensajes.append(("error", f"Fila {idx + 1} ({absc_text}): esta abscisa "
                                                f"no parece pertenecer a este tramo. Verifica "
                                                f"tus abscisas de los puntos límite (sección c)."))
                    continue

                try:
                    defl_input = dms_to_dd(float(row["Grados"]), float(row["Minutos"]), float(row["Segundos"]))
                except (TypeError, ValueError):
                    mensajes.append(("error", f"Fila {idx + 1} ({absc_text}): el ángulo de "
                                                f"deflexión no es válido."))
                    continue

                if tipo == "espiral_entrada":
                    l = a - p_inicio
                    defl_gt = spiral_deflection_deg(l, Rc, Le)
                elif tipo == "circular":
                    l = a - p_inicio
                    defl_gt = circular_deflection_deg(l, Rc)
                else:  # espiral_salida (medida desde ET)
                    l = p_fin - a
                    defl_gt = spiral_deflection_deg(l, Rc, Le)

                diff = abs(defl_input - defl_gt)
                if diff <= ANG_TOL:
                    n_validas += 1
                elif diff <= ANG_TOL * 10:
                    mensajes.append(("warning", f"Fila {idx + 1} ({absc_text}): la deflexión "
                                                  f"está muy cerca, pero fuera de la tolerancia. "
                                                  f"Revisa decimales."))
                else:
                    mensajes.append(("error", f"Fila {idx + 1} ({absc_text}): la deflexión "
                                                f"calculada no coincide con lo esperado."))
                abscisas_validas.append(a)

            return n_filas, n_validas, mensajes, abscisas_validas

        if st.button("Validar sección e)", key="btn_e"):
            tramos = [
                ("① Espiral de entrada (TE → EC)", df_esp1, "espiral_entrada", TE_gt, EC_gt),
                ("② Curva circular (EC → CE)", df_circ, "circular", EC_gt, CE_gt),
                ("③ Espiral de salida (CE → ET)", df_esp2, "espiral_salida", CE_gt, ET_gt),
            ]
            total_ok = 0
            total_filas = 0
            for nombre, df, tipo, p_ini, p_fin in tramos:
                st.markdown(f"#### {nombre}")
                n_filas, n_validas, mensajes, abscisas_validas = validar_tramo(
                    df, tipo, p_ini, p_fin, Rc, elements["Le"]
                )
                total_ok += n_validas
                total_filas += n_filas

                if n_filas == 0:
                    st.warning("⚠️ No ingresaste ninguna fila para este tramo.")
                else:
                    st.info(f"Deflexiones correctas: **{n_validas} de {n_filas}** filas evaluadas.")

                # Cobertura de puntos límite
                tiene_inicio = any(abs(a - p_ini) <= DIST_TOL * 2 for a in abscisas_validas)
                tiene_fin = any(abs(a - p_fin) <= DIST_TOL * 2 for a in abscisas_validas)
                if not tiene_inicio:
                    st.warning("⚠️ No se identificó el **punto inicial** de este tramo "
                               "en tu tabla (revisa tus abscisas de la sección c).")
                if not tiene_fin:
                    st.warning("⚠️ No se identificó el **punto final** de este tramo "
                               "en tu tabla (revisa tus abscisas de la sección c).")

                # Espaciamiento entre abscisas redondas
                if len(abscisas_validas) >= 3:
                    interiores = sorted(abscisas_validas)[1:-1]
                    no_redondas = [a for a in interiores if min(a % intervalo, intervalo - (a % intervalo)) > DIST_TOL]
                    if no_redondas:
                        st.warning(f"⚠️ Algunas abscisas intermedias no son múltiplos de "
                                   f"{intervalo} m. Revisa si tu intervalo de replanteo "
                                   f"coincide con el seleccionado arriba.")

                for tipo_msg, msg in mensajes:
                    if tipo_msg == "error":
                        st.error(f"❌ {msg}")
                    else:
                        st.warning(f"⚠️ {msg}")

            if total_filas > 0:
                registrar("deflexiones", "ok" if total_ok == total_filas else
                          ("close" if total_ok >= total_filas * 0.7 else "wrong"))
            else:
                registrar("deflexiones", None)

# ---------------------------------------------------------------
# Resumen
# ---------------------------------------------------------------
with tab_resumen:
    st.subheader("✅ Resumen general")
    st.markdown("Este resumen se actualiza cada vez que presionas un botón **Validar** "
                 "en alguna de las pestañas anteriores.")

    res = st.session_state.resultados
    if not res:
        st.info("Todavía no has validado ninguna sección. Usa las pestañas a), b), c), "
                "d) y e) y presiona los botones 'Validar...'.")
    else:
        ok = sum(1 for v in res.values() if v == "ok")
        close = sum(1 for v in res.values() if v == "close")
        wrong = sum(1 for v in res.values() if v == "wrong")
        sin_responder = sum(1 for v in res.values() if v is None)
        total = len(res)

        c1, c2, c3, c4 = st.columns(4)
        c1.metric("✅ Correctos", ok)
        c2.metric("⚠️ Cerca / revisar", close)
        c3.metric("❌ Incorrectos", wrong)
        c4.metric("➖ Sin responder", sin_responder)

        if total > 0:
            st.progress(ok / total)

        if wrong == 0 and close == 0 and sin_responder == 0 and total > 0:
            st.balloons()
            st.success("🎉 ¡Todo lo validado hasta ahora está correcto! Recuerda revisar "
                       "también que hayas completado **todas** las secciones (a-e) antes "
                       "de ir a campo.")
        else:
            st.markdown("Revisa las pestañas marcadas con ❌ o ⚠️ y vuelve a presionar "
                        "el botón **Validar** de esa sección cuando hayas corregido tus cálculos.")

st.markdown("---")
st.caption("Fórmulas de la clotoide según J. Cárdenas Grisales, *Diseño Geométrico de "
           "Carreteras* (2ª ed., Ecoe Ediciones), Manual de Diseño Geométrico de "
           "Carreteras, INVIAS (2011/2008, Tabla 3.21) y la guía de fórmulas de "
           "Espiral / Peralte / Sobreancho del curso. Verifica siempre con tu "
           "docente si tu curso utiliza una notación distinta para algún elemento.")