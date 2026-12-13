# Resumen de Bases de Datos de Proteínas Mitocondriales de Nematoda y Presencia de PCGs

## 1. Cobertura de Bases de Datos por Clado

| Clado | Especies Representadas | Total Péptidos PCGs | Tamaño FASTA (KB) | Tamaño DIAMOND (KB) |
| :--- | :---: | :---: | :---: | :---: |
| **clado_1** | 35 | 406 | 159.1 KB | 164.1 KB |
| **clado_3** | 118 | 1385 | 555.8 KB | 572.6 KB |
| **clado_4** | 54 | 509 | 204.6 KB | 210.9 KB |
| **clado_5** | 319 | 3215 | 1299.8 KB | 1338.7 KB |
| **clado_C** | 7 | 24 | 9.5 KB | 9.9 KB |
| **Total Pan-Nematoda** | **533** | **5539** | **2228.7 KB** | **2295.8 KB** |

## 2. Frecuencia de Presencia Génica por Clado (%)

| Clado | N | ATP6 | ATP8 | COX1 | COX2 | COX3 | CYTB | ND1 | ND2 | ND3 | ND4 | ND4L | ND5 | ND6 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **clado_1** | 35 | 91% | 57% | 97% | 91% | 91% | 91% | 91% | 91% | 91% | 91% | 91% | 91% | 91% |
| **clado_3** | 118 | 97% | 0% | 99% | 98% | 97% | 97% | 97% | 97% | 97% | 97% | 98% | 98% | 97% |
| **clado_4** | 54 | 76% | 0% | 80% | 78% | 81% | 81% | 76% | 78% | 78% | 80% | 78% | 80% | 78% |
| **clado_5** | 319 | 83% | 0% | 85% | 84% | 84% | 84% | 83% | 84% | 84% | 84% | 84% | 84% | 84% |
| **clado_C** | 7 | 29% | 0% | 29% | 29% | 29% | 29% | 29% | 29% | 29% | 29% | 29% | 29% | 29% |

> [!NOTE]
> * **Clado 2 (Enoplia + Triplonchida)**: Actualmente no existen en NCBI GenBank/RefSeq mitogenomas completos anotados con CDS para Enoplia ni Triplonchida (únicamente se dispone de códigos de barra parciales de COX1). Por diseño del pipeline, las muestras de Clado 2 se procesan automáticamente con la base de datos unificada `nematoda_all_clades_pcgs.dmnd`.
> * **Clado C (Chromadorea Basal / Plectida)**: Comprende mitogenomas de referencia completos de *Plectida* (*Plectus*) y basales marinos.
> * **ATP8**: Obsérvese la pérdida canónica de `ATP8` en los clados cromadóreos (Clados 3, 4, 5 y C) frente a su preservación en el Clado 1 (*Trichinellida* / *Dorylaimia*).
