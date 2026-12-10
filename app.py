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

if "validacion_archivos" not in st.session_state:
    st.session_state.validacion_archivos = {
        "fasta_valido": False,
        "gff_valido": False,
        "total_proteinas": 0,
        "filas_validas": 0,
        "validado": False,
    }

# =====================================================
# FUNCIONES DE VALIDACIÓN Y RECUPERACIÓN PROTEICA
# =====================================================

def validar_proteoma_faa(archivo):
    archivo.seek(0)
    total = 0
    secuencia_actual = False
    valido = True

    for linea in archivo:
        linea = linea.strip()

        if not linea:
            continue

        if linea.startswith(b">"):
            if total > 0 and not secuencia_actual:
                valido = False

            total += 1
            secuencia_actual = False
        else:
            if total == 0:
                valido = False
                break

            if not all(
                chr(caracter).isalpha() or caracter in b"*-."
                for caracter in linea
            ):
                valido = False
                break

            secuencia_actual = True
    if total > 0 and not secuencia_actual:
        valido = False
    
    if total == 0:
        valido = False
    
    archivo.seek(0)
    return valido, total

def validar_anotacion_gff(archivo, max_muestra=100):
    if archivo is None:
        return True, 0
        
    archivo.seek(0)
    filas_revisadas = 0
    filas_validas = 0
    valido = True
    
    for linea in archivo:
        try:
            linea = linea.decode("utf-8").strip()
        except UnicodeDecodeError:
            valido = False
            break
            
        if not linea or linea.startswith("#"):
            continue
        columnas = linea.split("\t")
        filas_revisadas += 1
        
        if len(columnas) != 9:
            valido = False
            break
        
        try:
            inicio = int(columnas[3])
            fin = int(columnas[4])
            
            if inicio < 1 or fin < inicio:
                valido = False
                break
        except ValueError:
            valido = False
            break

        filas_validas += 1

        if filas_revisadas >= max_muestra:
            break

    if filas_validas == 0:
        valido = False

    archivo.seek(0)
    return valido, filas_validas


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
#=====================================================
#CONFIGURACIÓN GENERAL
#=====================================================

st.set_page_config(
page_title="PhytoScan",
page_icon="🌿",
layout="wide"
)

#CONFIGURACIÓN VISUAL SEGÚN EL TEMA

tema = st.get_option("theme.base")

if tema == "dark":
    color_texto = "#FFFFFF"
    color_bordes = "#B0B0B0"
    color_ejes = "#FFFFFF"
else:
    color_texto = "#222222"
    color_bordes = "#444444"
    color_ejes = "#444444"

# =====================================================
#DATOS SIMULADOS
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
"conteo": 48,
"coincidencia_ruta": 88.0,
"subfamilia_dominante": "TPS-a / OSC"
},
"CYP": {
"conteo": 120,
"coincidencia_ruta": 91.0,
"subfamilia_dominante": "CYP71 / CYP72"
},
"PT": {
"conteo": 12,
"coincidencia_ruta": 95.0,
"subfamilia_dominante": "Precursores GPP/FPP"
}
},
"clusters": [
    {
        "cluster_id": "BGC #1",
        "cromosoma": "NC_068562.1",
        "inicio": 18385077,
        "fin": 18469892,
        "tamano_kb": 84.815,
        "firma_enzimatica": "Clúster candidato con genes CYP y OSC",
        "genes": [
            {
                "gene_id": "LOC102614590",
                "tipo": "CYP",
                "subfamilia": "CYP71",
                "inicio": 18385077,
                "fin": 18386956,
                "hebra": "-",
                "identidad_blast": 38.5
            },
            {
                "gene_id": "LOC102614883",
                "tipo": "OSC",
                "subfamilia": "OSC",
                "inicio": 18463565,
                "fin": 18469892,
                "hebra": "+",
                "identidad_blast": 85.9
            }
        ]
    },
    {
        "cluster_id": "BGC #2",
        "cromosoma": "NC_068563.1",
        "inicio": 30427421,
        "fin": 30453209,
        "tamano_kb": 25.788,
        "firma_enzimatica": "Clúster candidato con genes CYP y OSC/TPS",
        "genes": [
            {
                "gene_id": "LOC102625960",
                "tipo": "CYP",
                "subfamilia": "CYP71",
                "inicio": 30427421,
                "fin": 30429799,
                "hebra": "-",
                "identidad_blast": 40.9
            },
            {
                "gene_id": "LOC102618743",
                "tipo": "OSC",
                "subfamilia": "TPS-a",
                "inicio": 30432932,
                "fin": 30453209,
                "hebra": "-",
                "identidad_blast": 81.7
            }
        ]
    }
],
"evaluacion": {
"potencial_porcentaje": 78,
"nivel_riesgo_etiqueta": "POTENCIAL BIOINSECTICIDA ALTO",
"clase_compuesto": "Triterpenoides / Limonoides (Análogos de Azadiractina)",
"mecanismo_accion": "Disruptor alimentario y regulador de muda de insectos (Ecdisona)",
"nivel_confianza": "ALTO (BGC co-localizado en NC_068562.1 con homología promedio 62.2%)"
}
}

#=====================================================
#ENCABEZADO
#=====================================================

st.title("🌿 PhytoScan")
st.subheader(
"Minería in silico de clústeres biosintéticos "
"de terpenoides bioinsecticidas"
)

st.markdown("""
Autores: Anne Gabrielle López Martínez y Laura Cardona Guarín

Institución: Universidad Nacional de Colombia
""")

st.divider()

#=====================================================
#BARRA LATERAL
#=====================================================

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
        "Utiliza este genoma para comprobar el funcionamiento "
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

#Limpiar resultados/validación previa si cambian los archivos cargados

firma_entrada = (
    modo,
    getattr(archivo_faa, "name", None),
    getattr(archivo_faa, "size", None),
    getattr(archivo_gff, "name", None),
    getattr(archivo_gff, "size", None),
)

if st.session_state.get("firma_entrada_actual") != firma_entrada:
    st.session_state["firma_entrada_actual"] = firma_entrada
    st.session_state.resultados_reales = None
    st.session_state.validacion_archivos = {
        "fasta_valido": False,
        "gff_valido": False,
        "total_proteinas": 0,
        "filas_validas": 0,
        "validado": False,
    }

#=====================================================

#ESTADO DE CARGA (SIN LEER CONTENIDO HASTA EJECUTAR)

#=====================================================

val_actual = st.session_state.validacion_archivos
fasta_valido = val_actual["fasta_valido"]
gff_valido = val_actual["gff_valido"]
total_proteinas = val_actual["total_proteinas"]
filas_validas = val_actual["filas_validas"]
ya_validado = val_actual["validado"]

puede_ejecutar = (archivo_faa is not None) and bool(especie.strip())

if modo == "Analizar una planta":
    st.sidebar.markdown("Estado de archivos")
    
    if archivo_faa is None:
        st.sidebar.warning("Carga el proteoma (.faa).")
    elif not ya_validado:
        st.sidebar.info(
            f"Proteoma cargado: `{archivo_faa.name}` "
            "(se validará al ejecutar el análisis)."
        )
    else:
        if total_proteinas == 0 or not fasta_valido:
            st.sidebar.error("El archivo FASTA no tiene un formato válido.")
        else:
            st.sidebar.success(
                f"FASTA válido: {total_proteinas:,} proteínas."
            )
    if archivo_gff is None:
        st.sidebar.info(
            "Sin GFF3: no se podrá realizar "
            "la etapa de análisis de proteínas."
        )
    elif not ya_validado:
        st.sidebar.info(
            f"Anotación cargada: `{archivo_gff.name}` "
            "(se validará al ejecutar el análisis)."
        )
    else:
        if filas_validas == 0 or not gff_valido:
            st.sidebar.error(
                "El archivo GFF3 no tiene un formato válido."
            )
        else:
            st.sidebar.success(
                f"GFF3 válido: {filas_validas} registros revisados."
            )

st.sidebar.info(
"Actualmente se muestran datos simulados para "
"desarrollar y probar la interfaz."
)

#=====================================================
#ESTADO DE LOS ARCHIVOS EN LA PANTALLA PRINCIPAL
#=====================================================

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
            
            if not ya_validado:
                st.info(
                    "Archivo cargado y listo. La validación y el conteo "
                    "se realizarán al ejecutar el análisis."
                )
            elif fasta_valido:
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

            if not ya_validado:
                st.info(
                    "Archivo cargado y listo. La validación previa se "
                    "realizará al ejecutar el análisis."
                )
            elif gff_valido:
                st.success(
                    f"{filas_validas} registros GFF3 revisados en validación "
                    f"previa (el análisis completo procesa todo el archivo)."
                )
            else:
                st.error("El archivo GFF3 necesita revisión.")

        else:
            st.info(
                "No se ha cargado GFF3. "
                "El análisis espacial no estará disponible."
            )

    st.divider()

    if not ya_validado:
        if archivo_faa is not None and archivo_gff is not None:
            st.info(
                "Archivos cargados. Pulsa 'Ejecutar análisis' para validar "
                "y procesar los datos."
            )
        elif archivo_faa is not None:
            st.info(
                "Proteoma cargado. Sin GFF3 no se podrán localizar los genes "
                "en el genoma ni detectar clústeres por colocalización."
            )
        else:
            st.warning(
                "Carga un proteoma FASTA válido para continuar."
            )

    else:
        analisis_proteico_ok = (
            archivo_faa is not None
            and fasta_valido
            and total_proteinas > 0
        )

        analisis_espacial_ok = (
            analisis_proteico_ok
            and archivo_gff is not None
            and gff_valido
            and filas_validas > 0
        )

        if analisis_espacial_ok:
            st.success("Análisis proteico y espacial disponibles.")

        elif analisis_proteico_ok:
            st.success("Análisis de proteínas disponible.")
            st.warning(
                "Sin GFF3 no se podrán localizar los genes "
                "en el genoma ni detectar clústeres por colocalización."
            )

        else:
            st.warning(
                "Revisa los archivos cargados antes de continuar."
            )
# =====================================================
# EJECUCIÓN DEL PIPELINE REAL
# =====================================================

if modo == "Analizar una planta":

    st.subheader("Ejecución del análisis bioinformático")

    if not especie.strip():
        st.warning("Escribe el nombre científico de la especie.")

    if st.sidebar.button(
        "Ejecutar análisis",
        disabled=not puede_ejecutar,
        key="ejecutar_pipeline"
    ):

        ruta_faa = None
        ruta_gff = None

        try:
            with st.spinner(
                "Validando archivos y ejecutando PhytoScan: "
                "identificación de enzimas y detección de clústeres..."
            ):
                faa_ok, num_prot = validar_proteoma_faa(archivo_faa)
                gff_ok, num_gff = validar_anotacion_gff(archivo_gff)

                st.session_state.validacion_archivos = {
                    "fasta_valido": faa_ok,
                    "gff_valido": gff_ok,
                    "total_proteinas": num_prot,
                    "filas_validas": num_gff,
                    "validado": True,
                }

                if not faa_ok or num_prot == 0:
                    st.session_state.resultados_reales = None
                    st.error("El archivo FASTA no tiene un formato válido.")

                elif archivo_gff is not None and (not gff_ok or num_gff == 0):
                    st.session_state.resultados_reales = None
                    st.error("El archivo GFF3 no tiene un formato válido.")

                else:
                    with tempfile.NamedTemporaryFile(
                        suffix=".faa",
                        delete=False
                    ) as archivo_temporal:
                        archivo_temporal.write(archivo_faa.getvalue())
                        ruta_faa = archivo_temporal.name

                    if archivo_gff is not None:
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

    st.header("Reporte de diagnóstico biosintético")

    evaluacion = datos_prueba["evaluacion"]
    metadata = datos_prueba["metadata"]

    col1, col2 = st.columns(2)

    with col1:
        st.subheader("1. Potencial bioinsecticida estimado")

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

    # CONTEO DE ENZIMAS

    st.header("2. Identificación de enzimas clave")

    enzimas = datos_prueba["resumen_enzimas"]
    clusters = datos_prueba["clusters"]

    c1, c2, c3 = st.columns(3)

    c1.metric(
        "Terpeno sintasas (TPS)",
        enzimas["TPS"]["conteo"],
        f'{enzimas["TPS"]["coincidencia_ruta"]}% coincidencia'
    )

    c2.metric(
        "Citocromos P450 (CYP)",
        enzimas["CYP"]["conteo"],
        f'{enzimas["CYP"]["coincidencia_ruta"]}% coincidencia'
    )
    
    c3.metric(
        "Preniltransferasas (PT)",
        enzimas["PT"]["conteo"],
        f'{enzimas["PT"]["coincidencia_ruta"]}% coincidencia'
    )

    st.divider()

    # SECCIÓN 3. CLÚSTERES BIOSINTÉTICOS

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

                    df_genes = pd.DataFrame(genes)

                    if "isoformas" in df_genes.columns:
                        df_genes = df_genes.drop(columns=["isoformas"])

                    st.dataframe(
                        df_genes,
                        use_container_width=True,
                        hide_index=True
                    )

    else:

        st.warning(
            "No se detectaron clústeres que cumplan los criterios "
            "de colocalización establecidos. Esto no descarta la "
            "presencia de rutas biosintéticas en el genoma."
        )

else:
    st.header("Reporte de diagnóstico biosintético")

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
                f'{datos["coincidencia_ruta"]}% identidad promedio'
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

                        df_genes = pd.DataFrame(genes)

                        if "isoformas" in df_genes.columns:
                            df_genes = df_genes.drop(columns=["isoformas"])

                        st.dataframe(
                            df_genes,
                            use_container_width=True,
                            hide_index=True
                        )

        else:

            st.warning(
                "No se detectaron clústeres que cumplan los criterios "
                "de colocalización establecidos. Esto no descarta la "
                "presencia de rutas biosintéticas en el genoma."
            )

# =====================================================
# INFORMACIÓN Y VISUALIZACIÓN DEL CLÚSTER
# =====================================================

if modo == "Validar metodología":

    st.header("4. Arquitectura genómica de los clústeres")

    colores = {
        "TPS": "#2E8B57",
        "OSC": "#9370DB",
        "CYP": "#4682B4",
        "AT": "#DAA520",
        "PT": "#9370DB"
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

    st.markdown("""
    **Leyenda:**

    🟩 TPS: Terpeno sintasas

    🟪 OSC: Oxidoescualeno ciclasa

    🟦 CYP: Citocromos P450

    """)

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

        from matplotlib.patches import FancyArrowPatch, Patch

        colores = {
            "TPS": "#2ECC71",
            "OSC": "#BB86FC",
            "CYP": "#4EA8DE",
        }
        color_etiqueta = "#F8FAFC"
        color_eje = "#94A3B8"

        for idx_cluster, cluster in enumerate(resultado["clusters"]):
            inicio_bgc = cluster["inicio"]
            fin_bgc = cluster["fin"]
            longitud_kb = max((fin_bgc - inicio_bgc) / 1000.0, 0.1)
            genes_ordenados = sorted(
                cluster["genes"],
                key=lambda g: g["inicio"]
            )

            st.subheader(cluster["cluster_id"])
            st.write(
                f"**Contig:** {cluster['cromosoma']} | "
                f"**Región:** {inicio_bgc:,} - {fin_bgc:,} bp | "
                f"**Tamaño:** {cluster['tamano_kb']} kb"
            )
            st.write(cluster["firma_enzimatica"])

            fig, ax = plt.subplots(figsize=(10, 2.6))
            fig.patch.set_alpha(0)
            ax.patch.set_alpha(0)

            # Línea base del clúster en kb relativos
            ax.plot(
                [0, longitud_kb],
                [0, 0],
                color=color_eje,
                linewidth=2,
                zorder=1
            )

            for idx_gen, gen in enumerate(genes_ordenados):
                x_start = (gen["inicio"] - inicio_bgc) / 1000.0
                x_end = (gen["fin"] - inicio_bgc) / 1000.0

                hebra_raw = str(
                    gen.get("hebra", gen.get("strand", "+"))
                ).strip()
                hebra = -1 if hebra_raw == "-" else 1

                tipo_enzima = str(
                    gen.get("tipo") or gen.get("categoria") or "GEN"
                ).upper()
                color = colores.get(tipo_enzima, "#9CA3AF")

                gen_label = (
                    gen.get("protein_id")
                    or gen.get("gene_id")
                    or gen.get("id")
                    or f"Gen_{idx_gen + 1}"
                )

                min_ancho_kb = max(longitud_kb * 0.08, 1.2)

                if abs(x_end - x_start) < min_ancho_kb:
                    if hebra == 1:
                        x_end = min(
                            longitud_kb,
                            x_start + min_ancho_kb
                        )
                    else:
                        x_start = max(
                            0.0,
                            x_end - min_ancho_kb
                        )

                flecha = FancyArrowPatch(
                    (x_start, 0) if hebra == 1 else (x_end, 0),
                    (x_end, 0) if hebra == 1 else (x_start, 0),
                    arrowstyle="-|>,head_length=8,head_width=5",
                    color=color,
                    linewidth=2.5,
                    zorder=3,
                )
                ax.add_patch(flecha)

                y_text = 0.28 if idx_gen % 2 == 0 else -0.34
                va_align = "bottom" if y_text > 0 else "top"

                pct_val = (
                    gen.get("identidad_blast")
                    if gen.get("identidad_blast") is not None
                    else gen.get("identidad_pct")
                )
                ident = (
                    f" ({float(pct_val):.1f}%)"
                    if pct_val is not None else ""
                )

                ax.text(
                    (x_start + x_end) / 2,
                    y_text,
                    f"{tipo_enzima}{ident}\n{gen_label}",
                    ha="center",
                    va=va_align,
                    fontsize=9,
                    color=color_etiqueta,
                    fontweight="bold",
                )

            if len(genes_ordenados) >= 2:
                gap_kb = (
                    genes_ordenados[1]["inicio"]
                    - genes_ordenados[0]["fin"]
                ) / 1000.0

                mid_kb = (
                    ((genes_ordenados[0]["fin"] - inicio_bgc) / 1000.0)
                    + ((genes_ordenados[1]["inicio"] - inicio_bgc) / 1000.0)
                ) / 2.0

                if gap_kb >= 0:
                    ax.annotate(
                        f"Separación: {gap_kb:.1f} kb (<150 kb)",
                        xy=(mid_kb, 0.02),
                        xytext=(mid_kb, 0.14),
                        ha="center",
                        va="bottom",
                        fontsize=8.5,
                        fontweight="bold",
                        color="#FBBF24",
                        bbox=dict(
                            boxstyle="round,pad=0.2",
                            facecolor="#272112",
                            edgecolor="#FBBF24",
                            linewidth=0.7,
                        ),
                    )

            ax.set_xlim(
                -longitud_kb * 0.03,
                longitud_kb * 1.03
            )
            ax.set_ylim(-0.75, 0.75)
            ax.set_yticks([])
            ax.set_xlabel(
                "Posición relativa en el clúster (kb)",
                color=color_etiqueta,
                fontsize=9.5,
            )
            ax.tick_params(
                axis="x",
                colors=color_etiqueta,
                labelsize=8.5
            )

            for spine in ["top", "left", "right"]:
                ax.spines[spine].set_visible(False)

            ax.spines["bottom"].set_color(color_eje)

            if idx_cluster == 0:
                leyenda_items = [
                    Patch(
                        facecolor=colores["CYP"],
                        label="CYP (Citocromo P450)"
                    ),
                    Patch(
                        facecolor=colores["TPS"],
                        label="TPS (Terpeno sintasa)"
                    ),
                    Patch(
                        facecolor=colores["OSC"],
                        label="OSC (Oxidoescualeno ciclasa)"
                    ),
                ]

                ax.legend(
                    handles=leyenda_items,
                    loc="upper right",
                    frameon=True,
                    framealpha=0.95,
                    facecolor="#1E293B",
                    edgecolor=color_eje,
                    fontsize=8.0,
                    labelcolor=color_etiqueta,
                )

            st.pyplot(fig, use_container_width=True)
            plt.close(fig)

        st.caption(
            "Cada flecha representa un gen candidato. "
            "La orientación indica la hebra y el color identifica "
            "la categoría enzimática."
        )
        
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
            "especie": metadata.get("especie", especie),
            "archivo_proteoma": metadata.get("archivo_faa", ""),
            "total_bgcs": metadata.get("total_bgcs", 0),
            "potencial_bioinsecticida": evaluacion.get("potencial_porcentaje", 0),
            "nivel_potencial": evaluacion.get("nivel_riesgo_etiqueta", ""),
            "clase_compuesto": evaluacion.get("clase_compuesto", ""),
            "nivel_confianza": evaluacion.get("nivel_confianza", ""),
            "cluster": cluster.get("cluster_id", ""),
            "cromosoma": cluster.get("cromosoma", ""),
            "firma_enzimatica": cluster.get("firma_enzimatica", ""),
            "gen": gen.get("gene_id", ""),
            "tipo": gen.get("tipo", ""),
            "subfamilia": gen.get("subfamilia", ""),
            "inicio": gen.get("inicio", ""),
            "fin": gen.get("fin", ""),
            "hebra": gen.get("hebra", "")
        }
        for gen in cluster.get("genes", [])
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

        metadata = resultado.get("metadata", {})
        evaluacion = resultado.get("evaluacion", {})
        clusters = resultado.get("clusters", [])

        filas_csv = []

        for cluster in clusters:

            for gen in cluster.get("genes", []):

                gen_id = gen.get("gene_id") or gen.get("protein_id") or ""
                prot_id = gen.get("protein_id") or gen.get("gene_id") or ""

                filas_csv.append({
                    "especie": metadata.get("especie", ""),
                    "archivo_proteoma": metadata.get("archivo_faa", ""),
                    "total_bgcs": metadata.get("total_bgcs", len(clusters)),
                    "potencial_estimado": evaluacion.get("potencial_porcentaje", 0),
                    "nivel_potencial": evaluacion.get("nivel_riesgo_etiqueta", ""),
                    "clase_compuesto": evaluacion.get("clase_compuesto", ""),
                    "confianza": evaluacion.get("nivel_confianza", ""),
                    "cluster": cluster.get("cluster_id", ""),
                    "cromosoma": cluster.get("cromosoma", ""),
                    "inicio_cluster": cluster.get("inicio", ""),
                    "fin_cluster": cluster.get("fin", ""),
                    "gen": gen_id,
                    "protein_id": prot_id,
                    "tipo": gen.get("tipo", ""),
                    "subfamilia": gen.get("subfamilia", ""),
                    "identidad_blast": gen.get("identidad_blast", "N/A"),
                    "inicio_gen": gen.get("inicio", ""),
                    "fin_gen": gen.get("fin", ""),
                    "hebra": gen.get("hebra", ""),
                    "isoformas": str(gen.get("isoformas", []))
                })

        if not filas_csv:

            filas_csv.append({
                "especie": metadata.get("especie", ""),
                "archivo_proteoma": metadata.get("archivo_faa", ""),
                "total_bgcs": metadata.get("total_bgcs", 0),
                "potencial_estimado": evaluacion.get("potencial_porcentaje", 0),
                "nivel_potencial": evaluacion.get("nivel_riesgo_etiqueta", ""),
                "clase_compuesto": evaluacion.get("clase_compuesto", ""),
                "confianza": evaluacion.get("nivel_confianza", ""),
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
            gen.get("protein_id") or gen.get("gene_id")
            for cluster in clusters
            for gen in cluster.get("genes", [])
            if (gen.get("protein_id") or gen.get("gene_id"))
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
                "No hay proteínas candidatas en clústeres para exportar en FASTA."
            )
