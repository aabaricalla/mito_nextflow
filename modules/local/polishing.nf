// =============================================================================
// modules/local/polishing.nf
// Pulido de consenso con Medaka para lecturas Oxford Nanopore (ONT)
// Soporta modo cascada (Pass 1 HAC -> Pass 2 SUP) y modo de ronda única
// =============================================================================

process MEDAKA_POLISH {
    tag "${meta.id}"
    publishDir "${params.outdir}/${meta.clado_dir}/${meta.id}", mode: 'copy'
    
    input:
        tuple val(meta), path(assembly), path(fastq)
        
    output:
        tuple val(meta), path("final_assembly_polished.fasta"), emit: polished
        
    script:
    def plat = meta.platform ? meta.platform.toUpperCase() : "ONT"
    def is_ont = (plat.contains("ONT") || plat.contains("NANOPORE"))
    def do_polish = (params.polishing.toString() == "true")
    def mode = params.medaka_mode ?: "cascade"
    """
    run_medaka_safe() {
        local rc=0
        medaka_consensus "\$@" || rc=\$?
        # Propagar señales de OOM/HPC (137, 139, 140, 143) para habilitar errorStrategy retry con mayor RAM
        if [ "\$rc" -eq 137 ] || [ "\$rc" -eq 139 ] || [ "\$rc" -eq 140 ] || [ "\$rc" -eq 143 ]; then
            exit "\$rc"
        fi
        return 0
    }

    if [ "${do_polish}" = "true" ] && [ "${is_ont}" = "true" ] && [ -s "${assembly}" ]; then
        if [ "${mode}" = "cascade" ]; then
            echo "[+] Ejecutando Medaka Modo CASCADA (Paso 1: HAC '${params.medaka_model_hac}', Paso 2: SUP '${params.medaka_model_sup}')..."
            rm -rf medaka_out_p1 medaka_out_p2
            rm -f "${assembly}.fai" "${assembly}.map-ont.mmi" "${assembly}.mmi"
            
            echo "[+] Medaka Ronda 1 (HAC)..."
            run_medaka_safe \
                -i "${fastq}" \
                -d "${assembly}" \
                -o medaka_out_p1 \
                -t ${task.cpus} \
                -m "${params.medaka_model_hac}"
                
            DRAFT_P2="${assembly}"
            if [ -s "medaka_out_p1/consensus.fasta" ]; then
                echo "[+] Ronda 1 (HAC) exitosa. Iniciando Ronda 2 (SUP)..."
                DRAFT_P2="medaka_out_p1/consensus.fasta"
                rm -f "\${DRAFT_P2}.fai" "\${DRAFT_P2}.map-ont.mmi" "\${DRAFT_P2}.mmi"
            else
                echo "[!] Ronda 1 (HAC) no generó consenso. Intentando Ronda 2 directamente sobre ensamble base..."
            fi
            
            run_medaka_safe \
                -i "${fastq}" \
                -d "\${DRAFT_P2}" \
                -o medaka_out_p2 \
                -t ${task.cpus} \
                -m "${params.medaka_model_sup}"
                
            if [ -s "medaka_out_p2/consensus.fasta" ]; then
                echo "[+] Medaka Cascada (HAC -> SUP) completado exitosamente."
                cp medaka_out_p2/consensus.fasta final_assembly_polished.fasta
            elif [ -s "medaka_out_p1/consensus.fasta" ]; then
                echo "[!] Ronda 2 falló. Utilizando resultado de Ronda 1 (HAC)."
                cp medaka_out_p1/consensus.fasta final_assembly_polished.fasta
            else
                echo "[ADVERTENCIA] Ambas rondas de Medaka fallaron. Usando ensamble original."
                cp "${assembly}" final_assembly_polished.fasta
            fi
        else
            MODEL="${params.medaka_model}"
            if [ "${mode}" = "hac" ]; then
                MODEL="${params.medaka_model_hac}"
            elif [ "${mode}" = "sup" ]; then
                MODEL="${params.medaka_model_sup}"
            fi
            echo "Ejecutando pulido con Medaka monorronda (modelo: \${MODEL})..."
            rm -rf medaka_out
            rm -f "${assembly}.fai" "${assembly}.map-ont.mmi" "${assembly}.mmi"
            
            run_medaka_safe \
                -i "${fastq}" \
                -d "${assembly}" \
                -o medaka_out \
                -t ${task.cpus} \
                -m "\${MODEL}"
                
            if [ -s "medaka_out/consensus.fasta" ]; then
                cp medaka_out/consensus.fasta final_assembly_polished.fasta
            else
                echo "[ADVERTENCIA] Medaka falló o no generó consenso. Usando ensamble original."
                cp "${assembly}" final_assembly_polished.fasta
            fi
        fi
    else
        echo "Pulido omitido (No ONT o desactivado). Copiando directo."
        cp "${assembly}" final_assembly_polished.fasta
    fi
    """

    stub:
    """
    cp ${assembly} final_assembly_polished.fasta
    """
}
