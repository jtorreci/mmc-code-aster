# Prácticas de Salome-Meca y Code_Aster — Mecánica de Medios Continuos

Repositorio público de los scripts de geometría/mallado (Salome), ficheros de comandos (`.comm` de Code_Aster v15/v16), postprocesos en Python y tablas CSV de referencia del **Manual de prácticas de Cálculo Estructural y Geotécnico con Salome-Meca y Code_Aster** (Máster en Ingeniería de Caminos, Canales y Puertos · Escuela Politécnica, Universidad de Extremadura).

## Acceso rápido

### Opción 1 — Descarga directa (sin usar Git)
1. Pulsa el botón verde **`<> Code`** arriba a la derecha y selecciona **Download ZIP**.
2. Descomprime el archivo en una carpeta local sin espacios ni tildes (por ejemplo `C:\mmc_practicas\` o `~/mmc_practicas/`).

### Opción 2 — Clonar con Git
```bash
git clone https://github.com/jtorreci/mmc-code-aster.git
cd mmc-code-aster
```

## Estructura del repositorio

| Ruta | Contenido |
| :--- | :--- |
| `modulo_00_intro/0b_geometria/scripts/` | Construcción de la placa en GEOM clásico y SHAPER (`placa_geom.py`). |
| `modulo_00_intro/0c_mallado/scripts/` | Mallado `NETGEN_1D2D`, sub-malla local y exportación MED (`placa_smesh.py`). |
| `practica_01_placa_agujero/scripts/` | Placa con agujero (`C_PLAN`, $\sigma_0 = 120\,\text{MPa}$): `rectangulo_placa.py`, `rectangulo_agujero.py`, `lineal.comm`, `plastico_vmis.comm`, `postproceso_p01.py`. |
| `practica_02_muro_mensula/scripts/` | Muro en ménsula 2D (`D_PLAN` bimaterial + Mohr-Coulomb y teorías clásicas de empujes): `muro_geom_smesh.py`, `muro_lineal.comm`, `muro_mohr_coulomb.comm`, `postproceso_p02.py`. |
| `practica_03_muro_3d/scripts/` | Muro 3D con relleno parabólico, efecto arco y cuña 3D: `muro_3d_geom_smesh.py`, `muro_3d_lineal.comm`, `muro_3d_mohr_coulomb.comm`, `postproceso_p03_3d.py`, `extraer_cuna_3d_paravis.py`. |
| `practica_0*/resultados_reales/` | Tablas CSV reales generadas con Code_Aster 16.5 para contrastar los scripts de postproceso sin esperar al cálculo. |
| `generar_graficos_paravis.py` | Script por lotes para `pvbatch` (ParaVis / ParaView 5.11) que exporta las vistas de malla y resultados. |
| `verificador_manual.py` | Comprueba automáticamente todas las cifras de los cálculos manuales previos del manual. |

## Verificación rápida en Python 3

Los scripts de postproceso y verificación solo usan la biblioteca estándar de Python 3 (sin dependencias externas):

```bash
# Comprobar los cálculos manuales de referencia
python3 verificador_manual.py

# Ejecutar los postprocesos con las tablas reales incluidas en el repositorio
python3 practica_01_placa_agujero/scripts/postproceso_p01.py \
  --lineal practica_01_placa_agujero/resultados_reales/resultados_lineal.csv \
  --plastico practica_01_placa_agujero/resultados_reales/resultados_plastico.csv \
  --perfil-lineal practica_01_placa_agujero/resultados_reales/perfil_ligamento_lineal.csv \
  --perfil-plastico practica_01_placa_agujero/resultados_reales/perfil_ligamento_plastico.csv

python3 practica_02_muro_mensula/scripts/postproceso_p02.py \
  --lineal practica_02_muro_mensula/resultados_reales/resultados_muro_lineal.csv \
  --plastico practica_02_muro_mensula/resultados_reales/resultados_muro_mohr_coulomb.csv \
  --perfil-trasdos-lineal practica_02_muro_mensula/resultados_reales/perfil_trasdos_lineal.csv \
  --perfil-trasdos-mc practica_02_muro_mensula/resultados_reales/perfil_trasdos_mc.csv \
  --perfil-base-lineal practica_02_muro_mensula/resultados_reales/perfil_base_lineal.csv \
  --perfil-base-mc practica_02_muro_mensula/resultados_reales/perfil_base_mc.csv

python3 practica_03_muro_3d/scripts/postproceso_p03_3d.py \
  --lineal practica_03_muro_3d/resultados_reales/resultados_muro_3d_lineal.csv \
  --plastico practica_03_muro_3d/resultados_reales/resultados_muro_3d_mc.csv \
  --dir-perfiles practica_03_muro_3d/resultados_reales
```

## Flujo habitual en Salome-Meca

1. **Geometría y malla (`.med`):** cargar el script `.py` desde *File → Load Script* en Salome-Meca (o construir el modelo paso a paso siguiendo el manual).
2. **Cálculo en AsterStudy:** asociar la malla a la unidad `20`, el fichero `.rmed` de salida a la unidad `80` y los CSV de salida a las unidades `26`–`29` según la tabla de unidades del manual, e importar el `.comm` correspondiente.
3. **Postproceso visual y numérico:** abrir el `.rmed` en ParaVis y ejecutar el script `postproceso_p0*.py` sobre los CSV exportados.

## Autoría y contexto

Material docente elaborado por **Jesús Torrecilla Pinero** para la asignatura *Mecánica de Medios Continuos* (Máster en Ingeniería de Caminos, Canales y Puertos, Escuela Politécnica, Universidad de Extremadura).
