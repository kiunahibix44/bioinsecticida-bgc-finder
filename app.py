
import streamlit as st
import pandas as pd
import matplotlib.pyplot as plt
import io
import tempfile
import os

from Bio import SeqIO
from pygenomeviz import GenomeViz
from src.pipeline import run_pipeline

if "resultados_reales" not in st.session_state:
    st.session_state.resultados_reales = None
# =====================================================
# RECUPERACIÓN DE SECUENCIAS PROTEICAS
# =====================================================

def generar_fasta(ruta_faa, identificadores):

    identificadores = set(identificadores)
    secuencias = []

    for registro in SeqIO.parse(ruta_faa, "fasta"):
        if registro.id in identificadores:
            secuencias.append(registro)

    encontrados = {registro.id for registro in secuencias}
    no_encontrados = sorted(identificadores - encontrados)

    salida = io.StringIO()
    SeqIO.write(secuencias, salida, "fasta")

    return salida.getvalue(), no_encontrados
# =====================================================
# CONFIGURACIÓN GENERAL
# =====================================================

st.set_page_config(
    page_title="PhytoScan",
    page_icon="🌿",
    layout="wide"
)
# CONFIGURACIÓN VISUAL SEGÚN EL TEMA
tema = st.get_option("theme.base")

if tema == "dark":
    color_texto = "#FFFFFF"
    color_bordes = "#B0B0B0"
    color_ejes = "#FFFFFF"
    color_fondo_grafico = "#0E1117"
else:
    color_texto = "#222222"
    color_bordes = "#444444"
    color_ejes = "#444444"
    color_fondo_grafico = "#FFFFFF"

# =====================================================
# DATOS SIMULADOS
# =====================================================

datos_prueba = {
    "metadata": {
        "especie": "Citrus",
        "archivo_faa": "protein.faa",
        "estado": "COMPLETADO",
        "total_bgcs": 2
    },
    "resumen_enzimas": {
        "TPS": {
            "conteo": 12,
            "identidad_promedio": 68.2,
            "subfamilia_dominante": "TPS-a"
        },
        "OSC": {
            "conteo": 19,
            "identidad_promedio": 80.3,
            "subfamilia_dominante": "OSC / Triterpenoides"
        },
        "CYP": {
            "conteo": 65,
            "identidad_promedio": 46.7,
            "subfamilia_dominante": "CYP71"
        }
    },
   
    "clusters": [
        {
            "cluster_id": "BGC #1",
            "cromosoma": "NC_068562.1",
            "inicio": 18385077,
            "fin": 18469892,
            "tamano_kb": 84.81,
            "firma_enzimatica": "Clúster co-localizado característico de Triterpenoides / Limonoides",
            "genes": [
                {
                    "gene_id": "LOC102614590",
                    "protein_id": "XP_015382332.2",
                    "tipo": "CYP",
                    "subfamilia": "CYP71",
                    "inicio": 18385077,
                    "fin": 18386956,
                    "hebra": "-",
                    "identidad": 38.5
                },
                {
                    "gene_id": "LOC102614883",
                    "protein_id": "XP_006468116.2",
                    "tipo": "OSC",
                    "subfamilia": "OSC",
                    "inicio": 18463565,
                    "fin": 18469892,
                    "hebra": "+",
                    "identidad": 85.9
                }
            ]
        },
        {
            "cluster_id": "BGC #2",
            "cromosoma": "NC_068563.1",
            "inicio": 30427421,
            "fin": 30453209,
            "tamano_kb": 25.79,
            "firma_enzimatica": "Clúster co-localizado característico de Triterpenoides / Limonoides",
            "genes": [
                {
                    "gene_id": "LOC102625960",
                    "protein_id": "XP_015388813.2",
                    "tipo": "CYP",
                    "subfamilia": "CYP71",
                    "inicio": 30427421,
                    "fin": 30429799,
                    "hebra": "-",
                    "identidad": 40.9
                },
                {
                    "gene_id": "LOC102618743",
                    "protein_id": "XP_052288326.1",
                    "tipo": "OSC",
                    "subfamilia": "OSC / Triterpenoides",
                    "inicio": 30432932,
                    "fin": 30453209,
                    "hebra": "-",
                    "identidad": 81.7
                }
            ]
        }
    ],

    "evaluacion": {
        "potencial_porcentaje": 78,
        "nivel_riesgo_etiqueta": "POTENCIAL BIOINSECTICIDA ALTO",
        "clase_compuesto": "Triterpenoides / Limonoides (Análogos de Azadiractina)",
        "mecanismo_accion": "Disruptor alimentario y regulador de muda de insectos (Receptor de Ecdisona)",
        "nivel_confianza": "ALTO (BGC co-localizado en NC_068562.1 con homología promedio 62.2%)"
    }
}


# =====================================================
# ENCABEZADO
# =====================================================

st.title("🌿 PhytoScan")
st.subheader(
    "Minería in silico de clústeres biosintéticos "
    "de terpenoides bioinsecticidas"
)

st.markdown("""
**Autores:** Anne Gabrielle López Martínez y Laura Cardona Guarín

**Institución:** Universidad Nacional de Colombia
""")

st.divider()

# =====================================================
# BARRA LATERAL
# =====================================================

st.sidebar.title("Panel de análisis")

modo = st.sidebar.radio(
    "Modo de uso",
    [
        "Analizar una planta",
        "Validar metodología"
    ]
)

if modo == "Analizar una planta":
    st.sidebar.subheader("Datos de entrada")
    st.sidebar.caption(
    "Carga el proteoma (.faa) y la anotación genómica (.gff3) "
    "correspondientes a la misma especie."
)

    especie = st.sidebar.text_input(
        "Nombre científico de la especie",
        placeholder="Ej. Citrus sinensis"
    )

else:
    st.sidebar.subheader("Genomas de referencia")
    st.sidebar.caption(
    "Utiliza estos genomas para comprobar el funcionamiento "
    "de la metodología de PhytoScan."
)

    especie = st.sidebar.selectbox(
        "Seleccionar genoma de referencia",
        ["Citrus"]
    )

archivo_faa = st.sidebar.file_uploader(
    "Proteoma (.faa)",
    type=["faa", "fasta"]
)

archivo_gff = st.sidebar.file_uploader(
    "Anotación genómica (.gff3)",
    type=["gff3", "gff"]
)

# =====================================================
# VALIDACIÓN DE ARCHIVOS DE ENTRADA
# =====================================================
fasta_valido = False
gff_valido = False
total_proteinas = 0
filas_validas = 0
if modo == "Analizar una planta":

    st.sidebar.markdown("**Validación de archivos**")

    # Validar proteoma FASTA
    if archivo_faa is None:
        st.sidebar.warning("Carga el proteoma (.faa).")

    else:
        archivo_faa.seek(0)

        total_proteinas = 0
        secuencia_actual = False
        fasta_valido = True

        for linea in archivo_faa:

            linea = linea.strip()

            if not linea:
                continue

            if linea.startswith(b">"):

                if total_proteinas > 0 and not secuencia_actual:
                    fasta_valido = False

                total_proteinas += 1
                secuencia_actual = False

            else:

                if total_proteinas == 0:
                    fasta_valido = False
                    break

                if not all(
                    chr(caracter).isalpha() or caracter in b"*-."
                    for caracter in linea
                ):
                    fasta_valido = False
                    break

                secuencia_actual = True

        if total_proteinas > 0 and not secuencia_actual:
            fasta_valido = False

        archivo_faa.seek(0)

        if total_proteinas == 0 or not fasta_valido:
            st.sidebar.error("El archivo FASTA no tiene un formato válido.")

        else:
            st.sidebar.success(
                f"FASTA válido: {total_proteinas:,} proteínas."
            )

    # Validar anotación GFF3

    # Validar anotación GFF3 (opcional)
    if archivo_gff is None:

        st.sidebar.info(
            "Sin GFF3: se podrá realizar únicamente "
            "la etapa de análisis de proteínas."
        )

    else:
        archivo_gff.seek(0)

        filas_revisadas = 0
        filas_validas = 0
        gff_valido = True

        for linea in archivo_gff:

            try:
                linea = linea.decode("utf-8").strip()
            except UnicodeDecodeError:
                gff_valido = False
                break

            if not linea or linea.startswith("#"):
                continue

            columnas = linea.split("\t")
            filas_revisadas += 1

            if len(columnas) != 9:
                gff_valido = False
                break

            try:
                inicio = int(columnas[3])
                fin = int(columnas[4])

                if inicio < 1 or fin < inicio:
                    gff_valido = False
                    break

            except ValueError:
                gff_valido = False
                break

            filas_validas += 1

            if filas_revisadas >= 100:
                break

        archivo_gff.seek(0)

        if filas_validas == 0 or not gff_valido:
            st.sidebar.error(
                "El archivo GFF3 no tiene un formato válido."
            )

        else:
            st.sidebar.success(
                f"GFF3 válido: {filas_validas} registros revisados."
            )

    # Determinar las modalidades disponibles
    analisis_proteico_disponible = (
        archivo_faa is not None
        and fasta_valido
        and total_proteinas > 0
    )

    analisis_espacial_disponible = (
        analisis_proteico_disponible
        and archivo_gff is not None
        and gff_valido
        and filas_validas > 0
    )

    if analisis_espacial_disponible:

        st.sidebar.success(
            "Proteoma y GFF3 listos para el análisis."
        )

    elif analisis_proteico_disponible:

        st.sidebar.success(
            "Proteoma listo para análisis de proteínas."
        )
    elif archivo_gff is not None and gff_valido and filas_validas > 0:
        st.sidebar.success(
            f"GFF3 válido: {filas_validas:,} registros revisados."
        )
        st.sidebar.warning(
            "Falta cargar un proteoma FASTA (.faa) para continuar."
        )
    else:

        st.sidebar.warning(
            "Carga un proteoma FASTA válido para continuar."
        )

    # Confirmar disponibilidad de ambos archivos
    if archivo_faa is not None and archivo_gff is not None:

        if fasta_valido and total_proteinas > 0 and gff_valido and filas_validas > 0:
            st.sidebar.success("Los dos archivos están listos para el análisis.")
        else:
            st.sidebar.warning("Revisa los archivos antes de iniciar el análisis.")


st.sidebar.info(
    "Actualmente se muestran datos simulados para "
    "desarrollar y probar la interfaz."
)


# =====================================================
# ESTADO DE LOS ARCHIVOS EN LA PANTALLA PRINCIPAL
# =====================================================

if modo == "Analizar una planta":

    st.header("Estado de la carga de archivos")

    st.write(
        f"**Especie seleccionada:** "
        f"{especie if especie.strip() else 'No especificada'}"
    )

    col1, col2 = st.columns(2)

    with col1:

        st.subheader("Proteoma")

        if archivo_faa is not None:
            st.write(f"Archivo: `{archivo_faa.name}`")

            if fasta_valido:
                st.success(
                    f"{total_proteinas:,} proteínas detectadas."
                )
            else:
                st.error("El archivo FASTA necesita revisión.")

        else:
            st.warning("No se ha cargado el proteoma.")

    with col2:

        st.subheader("Anotación genómica")

        if archivo_gff is not None:
            st.write(f"Archivo: `{archivo_gff.name}`")

            if gff_valido:
                st.success(
                    f"{filas_validas} registros GFF3 revisados."
                )
            else:
                st.error("El archivo GFF3 necesita revisión.")

        else:
            st.info(
                "No se ha cargado GFF3. "
                "El análisis espacial no estará disponible."
            )

    st.divider()

    if analisis_espacial_disponible:

        st.success("Análisis proteico y espacial disponibles.")

        st.info(
            "Los archivos superaron la validación inicial. "
            "La identificación de enzimas y clústeres "
            "todavía no se ha ejecutado."
        )

    elif analisis_proteico_disponible:

        st.success("Análisis de proteínas disponible.")

        st.warning(
            "Sin GFF3 no se podrán localizar los genes "
            "en el genoma ni detectar clústeres por colocalización."
        )

        st.info(
            "La identificación y clasificación de proteínas "
            "podrá realizarse cuando se integre el motor bioinformático."
        )

    else:

        st.warning(
            "Carga un proteoma FASTA válido para continuar."
        )

# =====================================================
# EJECUCIÓN DEL PIPELINE REAL
# =====================================================

if modo == "Analizar una planta":

    st.subheader("Ejecución del análisis bioinformático")

    archivos_listos = (
        analisis_espacial_disponible
        and bool(especie.strip())
    )

    if not especie.strip():
        st.warning("Escribe el nombre científico de la especie.")

    if st.sidebar.button(
        "Ejecutar análisis",
        disabled=not archivos_listos,
        key="ejecutar_pipeline"
    ):

        ruta_faa = None
        ruta_gff = None

        try:
            with st.spinner(
                "Ejecutando PhytoScan: identificación de enzimas "
                "y detección de clústeres..."
            ):

                with tempfile.NamedTemporaryFile(
                    suffix=".faa",
                    delete=False
                ) as archivo_temporal:
                    archivo_temporal.write(archivo_faa.getvalue())
                    ruta_faa = archivo_temporal.name

                with tempfile.NamedTemporaryFile(
                    suffix=".gff",
                    delete=False
                ) as archivo_temporal:
                    archivo_temporal.write(archivo_gff.getvalue())
                    ruta_gff = archivo_temporal.name

                resultado = run_pipeline(
                    faa_path=ruta_faa,
                    gff_path=ruta_gff,
                    especie=especie.strip()
                )

                st.session_state.resultados_reales = resultado

            st.success("¡Análisis bioinformático completado!")

        except Exception as error:
            st.session_state.resultados_reales = None
            st.error(f"No fue posible completar el análisis: {error}")

        finally:
            if ruta_faa and os.path.exists(ruta_faa):
                os.remove(ruta_faa)

            if ruta_gff and os.path.exists(ruta_gff):
                os.remove(ruta_gff)

    if st.session_state.resultados_reales is not None:

        st.success("Hay resultados reales disponibles para consultar.")

# =====================================================
# DIAGNÓSTICO GENERAL
# =====================================================

if modo == "Validar metodología":

    st.info(
        "Modo de validación: los siguientes resultados son "
        "datos simulados para probar la interfaz. "
        "No representan resultados experimentales."
    )

    st.header("1. Reporte de diagnóstico biosintético")

    evaluacion = datos_prueba["evaluacion"]
    metadata = datos_prueba["metadata"]

    col1, col2 = st.columns(2)

    with col1:
        st.subheader("Potencial bioinsecticida estimado")

        st.progress(
            evaluacion["potencial_porcentaje"] / 100
        )

        st.metric(
            "Potencial estimado",
            f'{evaluacion["potencial_porcentaje"]}%'
        )

        st.warning(evaluacion["nivel_riesgo_etiqueta"])

        st.write("**Clase de compuesto:**")
        st.write(evaluacion["clase_compuesto"])

        st.write("**Mecanismo de acción:**")
        st.write(evaluacion["mecanismo_accion"])

    with col2:
        st.subheader("Resumen del análisis")

        st.write(f"**Especie:** {especie}")
        st.write(f"**Archivo de entrada:** {metadata['archivo_faa']}")
        st.write(f"**Clústeres detectados:** {metadata['total_bgcs']}")
        st.write(f"**Confianza:** {evaluacion['nivel_confianza']}")

    st.divider()

    # IDENTIFICACIÓN DE ENZIMAS

    st.header("2. Identificación de enzimas clave")

    enzimas = datos_prueba["resumen_enzimas"]

    c1, c2, c3 = st.columns(3)

    c1.metric(
        "Terpeno sintasas (TPS)",
        enzimas["TPS"]["conteo"],
        f'{enzimas["TPS"]["identidad_promedio"]}% identidad promedio'
    )
    c1.caption(f'Subfamilia dominante: {enzimas["TPS"]["subfamilia_dominante"]}')

    c2.metric(
        "Oxidoescualeno ciclasas (OSC)",
        enzimas["OSC"]["conteo"],
        f'{enzimas["OSC"]["identidad_promedio"]}% identidad promedio'
    )
    c2.caption(f'Subfamilia dominante: {enzimas["OSC"]["subfamilia_dominante"]}')

    c3.metric(
        "Citocromos P450 (CYP)",
        enzimas["CYP"]["conteo"],
        f'{enzimas["CYP"]["identidad_promedio"]}% identidad promedio'
    )
    
    c3.caption(f'Subfamilia dominante: {enzimas["CYP"]["subfamilia_dominante"]}')

    st.divider()

    # CLÚSTERES BIOSINTÉTICOS IDENTIFICADOS

    st.header("3. Clústeres biosintéticos identificados")

    clusters = datos_prueba["clusters"]

    for i, cluster in enumerate(clusters, start=1):

        nombre_cluster = cluster.get(
            "cluster_id",
            f"BGC #{i}"
        )

        with st.expander(nombre_cluster, expanded=True):

            st.write(
                f"**Cromosoma o contig:** {cluster['cromosoma']}"
            )

            st.write(f"**Inicio:** {cluster['inicio']}")

            st.write(f"**Fin:** {cluster['fin']}")

            st.write(
                f"**Firma enzimática:** {cluster['firma_enzimatica']}"
            )

            genes = cluster["genes"]

            st.write(f"**Genes candidatos:** {len(genes)}")

            st.dataframe(
                pd.DataFrame(
                    genes,
                    columns=[
                        "gene_id",
                        "protein_id",
                        "tipo",
                        "subfamilia",
                        "inicio",
                        "fin",
                        "hebra",
                        "identidad"
                    ]
                ),
                use_container_width=True,
                hide_index=True
            )

    st.divider()

else:

    st.header("1. Reporte de diagnóstico biosintético")

    resultado = st.session_state.resultados_reales

    if resultado is None:

        st.info(
            "Carga un proteoma FASTA y una anotación GFF3 válidos "
            "y ejecuta el análisis para visualizar los resultados."
        )

    else:

        evaluacion = resultado["evaluacion"]
        metadata = resultado["metadata"]
        enzimas = resultado["resumen_enzimas"]
        clusters = resultado["clusters"]

        st.subheader("1. Evaluación del potencial bioinsecticida")

        col1, col2 = st.columns(2)

        with col1:

            porcentaje = evaluacion["potencial_porcentaje"]

            st.progress(max(0, min(porcentaje, 100)) / 100)

            st.metric(
                "Índice de potencial estimado",
                f"{porcentaje}%"
            )

            st.warning(evaluacion["nivel_riesgo_etiqueta"])

            st.write("**Clase de compuesto:**")
            st.write(evaluacion["clase_compuesto"])

            st.write("**Mecanismo de acción propuesto:**")
            st.write(evaluacion["mecanismo_accion"])

        with col2:

            st.write(f"**Especie:** {metadata['especie']}")
            st.write(f"**Estado:** {metadata['estado']}")
            st.write(f"**Proteoma:** {metadata['archivo_faa']}")
            st.write(f"**Clústeres detectados:** {metadata['total_bgcs']}")
            st.write(f"**Confianza:** {evaluacion['nivel_confianza']}")

        st.caption(
            "El porcentaje es un índice heurístico de priorización "
            "computacional; no representa una probabilidad ni demuestra "
            "actividad bioinsecticida."
        )

        st.divider()

        st.header("2. Identificación de enzimas clave")

        c1, c2, c3 = st.columns(3)

        for columna, tipo, nombre in [
            (c1, "TPS", "Terpeno sintasas"),
            (c2, "OSC", "Oxidoescualeno ciclasa"),
            (c3, "CYP", "Citocromos P450")
        ]:

            datos = enzimas[tipo]

            columna.metric(
                nombre,
                datos["conteo"],
                f'{datos["identidad_promedio"]}% identidad promedio'
            )

            columna.caption(
                f'Subfamilia dominante: {datos["subfamilia_dominante"]}'
            )

        st.divider()

        st.header("3. Clústeres biosintéticos identificados")

        if clusters:

            for i, cluster in enumerate(clusters, start=1):

                nombre_cluster = cluster.get(
                    "cluster_id",
                    f"BGC #{i}"
                )

                with st.expander(nombre_cluster, expanded=True):

                    st.write(
                        f"**Cromosoma o contig:** "
                        f"{cluster.get('cromosoma', 'No especificado')}"
                    )

                    st.write(
                        f"**Inicio:** {cluster.get('inicio', 'No especificado')}"
                    )

                    st.write(
                        f"**Fin:** {cluster.get('fin', 'No especificado')}"
                    )

                    st.write(
                        f"**Firma enzimática:** "
                        f"{cluster.get('firma_enzimatica', 'No especificada')}"
                    )

                    genes = cluster.get("genes", [])

                    if genes:
                        st.write(f"**Genes candidatos:** {len(genes)}")
                        st.dataframe(
                            pd.DataFrame(genes),
                            use_container_width=True,
                            hide_index=True
                        )

        else:

            st.warning(
                "No se detectaron clústeres que cumplan los criterios "
                "de colocalización establecidos. Esto no descarta la "
                "presencia de rutas biosintéticas en el genoma."
            )

# Seccion de validacion
# =====================================================
# INFORMACIÓN DEL CLÚSTER
# =====================================================

# =====================================================
# INFORMACIÓN Y VISUALIZACIÓN DE LOS CLÚSTERES
# =====================================================


if modo == "Validar metodología":

    st.header("4. Arquitectura genómica de los clústeres")

    colores = {
        "TPS": "#2E8B57",
        "OSC": "#9370DB",
        "CYP": "#4682B4"
    }

    for cluster in datos_prueba["clusters"]:

        st.subheader(cluster["cluster_id"])

        st.write(
            f"**Contig:** {cluster['cromosoma']} | "
            f"**Región:** {cluster['inicio']:,} - "
            f"{cluster['fin']:,} bp | "
            f"**Tamaño:** {cluster['tamano_kb']} kb"
        )

        st.write(cluster["firma_enzimatica"])

        gv = GenomeViz()

        track = gv.add_feature_track(
            name=cluster["cluster_id"],
            segments=(cluster["inicio"], cluster["fin"])
        )

        track.add_sublabel()

        for gen in cluster["genes"]:

            color = colores.get(gen["tipo"], "#808080")
            hebra = 1 if gen["hebra"] == "+" else -1

            track.add_feature(
                start=gen["inicio"],
                end=gen["fin"],
       
                strand=hebra,
                plotstyle="bigarrow",
                arrow_shaft_ratio=0.10,
                label=gen["gene_id"],
                fc=color,
                ec=color_bordes,
                lw=0.8,
                text_kws=dict(
                    rotation=0,
                    hpos="center",
                    size=8,
                    color=color_texto
                )
            )

        fig = gv.plotfig()
        fig.patch.set_alpha(0)

        for ax in fig.axes:
            ax.patch.set_alpha(0)
            ax.set_facecolor("none")
            ax.tick_params(
                    axis="both",
                    colors=color_texto,
                    labelcolor=color_texto
            )
            ax.tick_params(colors=color_texto)
            ax.xaxis.label.set_color(color_texto)
            ax.yaxis.label.set_color(color_texto)
            ax.title.set_color(color_texto)

            for spine in ax.spines.values():
                spine.set_color(color_bordes)

            for texto in ax.texts:
                texto.set_color(color_texto)

        st.pyplot(fig, use_container_width=True)
        plt.close(fig)

    st.caption(
        "Cada flecha representa un gen candidato. "
        "La orientación indica la hebra y el color identifica "
        "la categoría enzimática."
    )
else:

    resultado = st.session_state.resultados_reales

    if resultado is None:

        st.info(
            "La arquitectura genómica aparecerá después "
            "de ejecutar el análisis."
        )

    elif not resultado["clusters"]:

        st.warning(
            "No hay clústeres disponibles para visualizar."
        )

    else:

        st.header("4. Arquitectura genómica de los clústeres")

        colores = {
            "TPS": "#2E8B57",
            "OSC": "#9370DB",
            "CYP": "#4682B4"
        }

        for cluster in resultado["clusters"]:

            st.subheader(cluster["cluster_id"])

            st.write(
                f"**Contig:** {cluster['cromosoma']} | "
                f"**Región:** {cluster['inicio']:,} - "
                f"{cluster['fin']:,} bp | "
                f"**Tamaño:** {cluster['tamano_kb']} kb"
            )

            st.write(cluster["firma_enzimatica"])

            gv = GenomeViz()

            track = gv.add_feature_track(
                name=cluster["cluster_id"],
                segments=(cluster["inicio"], cluster["fin"])
            )

            track.add_sublabel()

            for gen in cluster["genes"]:

                color = colores.get(gen["tipo"], "#808080")
                hebra = 1 if gen["hebra"] == "+" else -1

                track.add_feature(
                    start=gen["inicio"],
                    end=gen["fin"],
                    strand=hebra,
                    plotstyle="bigarrow",
                    label=gen["gene_id"],
                    fc=color,
                    ec=color_bordes,
                    lw=0.8,
                    text_kws=dict(
                        rotation=0,
                        hpos="center",
                        size=8,
                        color=color_texto
                    )
                )

            fig = gv.plotfig()
            fig.patch.set_facecolor(color_fondo_grafico)

            for ax in fig.axes:
                ax.set_facecolor(color_fondo_grafico)
                ax.tick_params(colors=color_texto)
                ax.xaxis.label.set_color(color_texto)
                ax.yaxis.label.set_color(color_texto)
                ax.title.set_color(color_texto)

                for spine in ax.spines.values():
                    spine.set_color(color_bordes)

                for texto in ax.texts:
                    texto.set_color(color_texto)

            st.pyplot(fig, use_container_width=True)
            plt.close(fig)

        st.caption(
            "Cada flecha representa un gen candidato. "
            "La orientación indica la hebra y el color identifica "
            "la categoría enzimática."
        )

st.divider()

# =====================================================
# EXPORTACIÓN
# =====================================================

st.divider()
st.header("Exportación de resultados")

if modo == "Validar metodología":

    metadata = datos_prueba["metadata"]
    evaluacion = datos_prueba["evaluacion"]
    cluster = datos_prueba["clusters"][0]

    datos_csv = [
        {
            "especie": metadata["especie"],
            "archivo_proteoma": metadata["archivo_faa"],
            "total_bgcs": metadata["total_bgcs"],
            "potencial_bioinsecticida": evaluacion["potencial_porcentaje"],
            "nivel_potencial": evaluacion["nivel_riesgo_etiqueta"],
            "clase_compuesto": evaluacion["clase_compuesto"],
            "nivel_confianza": evaluacion["nivel_confianza"],
            "cluster": cluster["cluster_id"],
            "cromosoma": cluster["cromosoma"],
            "firma_enzimatica": cluster["firma_enzimatica"],
            "gen": gen["gene_id"],
            "tipo": gen["tipo"],
            "subfamilia": gen["subfamilia"],
            "inicio": gen["inicio"],
            "fin": gen["fin"],
            "hebra": gen["hebra"]
        }
        for gen in cluster["genes"]
    ]

    archivo_csv = pd.DataFrame(datos_csv).to_csv(index=False)

    st.download_button(
        "Descargar resumen y genes en CSV",
        data=archivo_csv,
        file_name="PhytoScan_resultados_prueba.csv",
        mime="text/csv",
        key="descarga_csv"
    )

    st.info(
        "La descarga de proteínas FASTA está disponible en "
        "el modo 'Analizar una planta', después de ejecutar "
        "el pipeline con archivos reales."
    )

    st.caption(
    "El CSV corresponde a datos de demostración, "
    "no a resultados reales del pipeline."
    )

else:

    resultado = st.session_state.resultados_reales

    if resultado is None:

        st.info(
            "La exportación estará disponible después "
            "de ejecutar el análisis."
        )

    else:

        metadata = resultado["metadata"]
        evaluacion = resultado["evaluacion"]
        clusters = resultado["clusters"]

        filas_csv = []

        for cluster in clusters:

            for gen in cluster["genes"]:

                filas_csv.append({
                    "especie": metadata["especie"],
                    "archivo_proteoma": metadata["archivo_faa"],
                    "total_bgcs": metadata["total_bgcs"],
                    "potencial_estimado": evaluacion["potencial_porcentaje"],
                    "nivel_potencial": evaluacion["nivel_riesgo_etiqueta"],
                    "clase_compuesto": evaluacion["clase_compuesto"],
                    "confianza": evaluacion["nivel_confianza"],
                    "cluster": cluster["cluster_id"],
                    "cromosoma": cluster["cromosoma"],
                    "inicio_cluster": cluster["inicio"],
                    "fin_cluster": cluster["fin"],
                    "gen": gen["gene_id"],
                    "protein_id": gen["protein_id"],
                    "tipo": gen["tipo"],
                    "subfamilia": gen["subfamilia"],
                    "identidad_blast": gen["identidad_blast"],
                    "inicio_gen": gen["inicio"],
                    "fin_gen": gen["fin"],
                    "hebra": gen["hebra"],
                    "isoformas": str(gen.get("isoformas", []))
                })

        if not filas_csv:

            filas_csv.append({
                "especie": metadata["especie"],
                "archivo_proteoma": metadata["archivo_faa"],
                "total_bgcs": metadata["total_bgcs"],
                "potencial_estimado": evaluacion["potencial_porcentaje"],
                "nivel_potencial": evaluacion["nivel_riesgo_etiqueta"],
                "clase_compuesto": evaluacion["clase_compuesto"],
                "confianza": evaluacion["nivel_confianza"],
                "observacion": "No se detectaron clústeres candidatos."
            })

        archivo_csv = pd.DataFrame(filas_csv).to_csv(
            index=False
        ).encode("utf-8-sig")

        st.download_button(
            "Descargar resultados reales en CSV",
            data=archivo_csv,
            file_name="PhytoScan_resultados_reales.csv",
            mime="text/csv",
            key="descarga_csv_real"
        )

        identificadores = sorted({
            gen["protein_id"]
            for cluster in clusters
            for gen in cluster["genes"]
        })

        if identificadores and archivo_faa is not None:

            contenido_faa = archivo_faa.getvalue().decode("utf-8")
            fasta, faltantes = generar_fasta(
                io.StringIO(contenido_faa),
                identificadores
            )

            if fasta:

                st.download_button(
                    "Descargar proteínas candidatas en FASTA",
                    data=fasta,
                    file_name="PhytoScan_proteinas_candidatas.fasta",
                    mime="text/plain",
                    key="descarga_fasta_real"
                )

            if faltantes:
                st.warning(
                    f"No se recuperaron estas proteínas: {faltantes}"
                )

        else:

            st.info(
                "No hay proteínas candidatas asociadas a clústeres "
                "para exportar en FASTA."
            )

        st.caption(
            "Los archivos corresponden al análisis computacional "
            "realizado sobre los archivos de entrada. Las predicciones "
            "requieren validación experimental."
        )
st.caption(
    "PhytoScan | Universidad Nacional de Colombia | "
    "Versión de desarrollo"
)
