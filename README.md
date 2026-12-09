# bioinsecticida-bgc-finder
# 🌿 PhytoScan (`bioinsecticida-bgc-finder`)

Herramienta bioinformática en Python y Streamlit para la detección automatizada de **Clústeres de Genes Biosintéticos (BGCs)** de terpenoides bioinsecticidas a partir de proteomas anotados (`.faa`) y coordenadas genómicas (`.gff3`).

**Autores:** Anne Gabrielle López Martínez y Laura Cardona Guarín  
**Institución:** Universidad Nacional de Colombia

---

## Arquitectura del proyecto

El flujo integra filtrado de dominios proteicos, homología funcional, colocalización genómica y evaluación heurística de potencial bioinsecticida:

1. **Filtrado de dominios HMM (`src/hmmer_runner.py`):** Busca candidatos frente a `databases/terpene_domains.hmm` (perfiles Pfam para terpeno sintasas `PF01397` y `PF03936`, oxidoescualeno ciclasas `PF13243` y `PF13249`, y citocromos P450 `PF00067`).
2. **Homología funcional (`src/blast_runner.py`):** Evalúa secuencias candidatas con `blastp` contra la base curada `databases/terpene_bioinsecticide_refs.faa` (secuencias de referencia de *Azadirachta indica* y *Tanacetum cinerariifolium* obtenidas de UniProt).
3. **Colocalización espacial (`src/gff_cluster.py`):** Cruza las coordenadas en el archivo `.gff3` para detectar la co-localización física de enzimas ancla (`TPS`/`OSC`) y enzimas decoradoras (`CYP`) dentro de ventanas genómicas de hasta `150 kb` (`max_distance_bp = 150000`).
4. **Evaluación de potencial (`src/scorer.py`):** Calcula el índice heurístico de potencial bioinsecticida (%), clase química dominante (Limonoides, Sesquiterpenos, Piretrinas), mecanismo de acción y nivel de confianza.
5. **Orquestación (`src/pipeline.py`):** Expone `run_pipeline(faa_path, gff_path, especie, ...)` devolviendo un diccionario estructurado con `metadata`, `resumen_enzimas`, `clusters` y `evaluacion`.
6. **Interfaz web (`app.py`):** Aplicación interactiva en Streamlit con carga de archivos (`.faa` y `.gff3`), visualización de arquitectura genómica (`pygenomeviz` y `matplotlib`) y exportación en CSV y FASTA.

---

## Estructura del repositorio

```text
bioinsecticida-bgc-finder/
├── app.py
├── environment.yml
├── README.md
├── data/                        # Proteomas y GFF3 locales (ignorados por .gitignore)
├── databases/
│   ├── terpene_domains.hmm      # Perfiles HMM + índices (.h3f, .h3i, .h3m, .h3p)
│   └── terpene_bioinsecticide_refs.faa  # Base de referencia + índices terpene_refs_db.*
└── src/
    ├── __init__.py
    ├── hmmer_runner.py
    ├── blast_runner.py
    ├── gff_cluster.py
    ├── scorer.py
    └── pipeline.py