# Prácticas de Salome-Meca y Code_Aster: Mecánica de Medios Continuos

Repositorio público de los scripts de geometría y mallado (Salome), los ficheros de mando (`.comm` de Code_Aster v16.5), los postprocesos en Python y las tablas CSV de referencia del **Manual de prácticas de Cálculo Estructural y Geotécnico con Salome-Meca y Code_Aster** (Máster en Ingeniería de Caminos, Canales y Puertos, Escuela Politécnica, Universidad de Extremadura).

## Descarga

**Sin Git:** pulsa el botón verde **`<> Code`** y elige **Download ZIP**. Descomprime el archivo en una carpeta sin espacios ni tildes, por ejemplo `C:\mmc_practicas\` o `~/mmc_practicas/`.

**Con Git:**
```bash
git clone https://github.com/jtorreci/mmc-code-aster.git
cd mmc-code-aster
```

## Comentarios sin tildes en los `.comm`

Los comentarios de los ficheros `.comm` están escritos a propósito sin tildes ni eñes. AsterStudy, en Salome-Meca 2023 para Windows, no ejecuta el `.comm` importado, sino una copia que reescribe con la codificación de Windows (cp1252), y Code_Aster falla con un `SyntaxError` en la primera tilde, aunque esté en un comentario. Escribe también así tus propios `.comm`. El apartado 1.5.2 del manual explica el problema.

## Estructura del repositorio

Las carpetas conservan la numeración con la que se crearon; la columna «Práctica» da el número que tienen en el manual (la práctica *n* ocupa el capítulo *n* + 1).

| Carpeta | Práctica | Contenido |
| :--- | :---: | :--- |
| `modulo_00_intro/` | — | Placa introductoria en GEOM y SHAPER (`placa_geom.py`) y su mallado con sub-malla (`placa_smesh.py`). |
| `practica_04_portico_pandeo/` | 1 | Pórtico metálico de barras: cálculo lineal, pandeo y segundo orden con imperfección. |
| `practica_01_placa_agujero/` | 2 | Placa con agujero en tensión plana: concentración de tensiones y plasticidad de Von Mises. |
| `practica_05_deposito_axis_termico/` | 3 | Depósito cilíndrico axisimétrico: membrana, gradiente térmico y fluencia. |
| `practica_06_viga_hormigon_armado/` | 4 | Viga de hormigón armado: modelo 1D, armaduras en 2D, efectos diferidos y daño de Mazars. |
| `practica_07_tunel_fases/` | 5 | Túnel excavado por fases en Mohr-Coulomb: curva característica y sostenimiento. |
| `practica_08_presa_gravedad/` | 6 | Presa de gravedad: base rígida, cimiento elástico y contacto unilateral en la junta. |
| `practica_02_muro_mensula/` | 7 (Partes I y II) | Muro en ménsula 2D bimaterial, elástico y con Mohr-Coulomb no asociado. |
| `practica_03_muro_3d/` | 7 (Parte III) | Muro 3D con relleno parabólico, efecto arco y extracción de la cuña en ParaVis. |
| `practica_09_losa_puente_esviado/` | 8 | Losa de puente esviado sobre pilares (placas DKT): apoyos puntuales, capiteles y apoyo unilateral. |
| `practica_10_viga_armada_abolladura/` | 9 | Viga armada de alma esbelta: pandeo lineal y cálculo GMNI con imperfección. |
| `practica_11_pasarela_dinamica/` | 10 | Pasarela peatonal: estático, modal, respuesta dinámica y amortiguador de masa sintonizada. |
| `practica_12_placa_anclaje_3d/` | 11 | Placa de anclaje 3D con contacto y pernos. |

Cada carpeta de práctica tiene:

- `scripts/`: el script de geometría y malla (`*_geom_smesh.py`), los ficheros `.comm`, el postproceso `postproceso_pNN.py` y sus pruebas `test_postproceso_pNN.py`;
- `resultados_reales/`: las tablas CSV que produjo Code_Aster 16.5, para comprobar los postprocesos sin esperar al cálculo.

En la raíz están `verificador_manual.py`, que comprueba las cifras de los cálculos manuales del manual, y los scripts por lotes de ParaVis: `generar_graficos_paravis.py` (prácticas 2 y 7) y `generar_graficos_paravis_nuevas.py` (el resto).

## Comprobación rápida en Python 3

Los postprocesos, sus pruebas y el verificador solo usan la biblioteca estándar.

```bash
# Cálculos manuales de referencia
python3 verificador_manual.py

# Pruebas del postproceso de una práctica (por ejemplo, el pórtico)
cd practica_04_portico_pandeo/scripts
python3 -m unittest test_postproceso_p04

# Opciones de cada postproceso
python3 postproceso_p04.py --help
```

## Flujo de trabajo en Salome-Meca

1. **Geometría y malla:** carga el script `*_geom_smesh.py` con *File → Load Script*; escribe la malla `.med`.
2. **Cálculo en AsterStudy:** importa el `.comm` y asocia las unidades lógicas según la tabla de unidades del manual (malla en la 20, CSV en la 26 y siguientes, resultado `.rmed` en la 80).
3. **Postproceso:** abre el `.rmed` en ParaVis y ejecuta `postproceso_pNN.py` sobre los CSV exportados.

## Autoría

Material docente de Jesús Torrecilla Pinero para la asignatura *Mecánica de Medios Continuos* (Máster en Ingeniería de Caminos, Canales y Puertos, Escuela Politécnica, Universidad de Extremadura).
