#!/usr/bin/env python3
import sys
import os
import re
import glob
import shutil
import subprocess
import time
import concurrent.futures
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation

def render_highres_mitos_plot(fasta_file, bed_file, output_dir, sample_id=None, species=None):
    """
    Genera diagramas lineales de anotación de alta resolución (300 DPI, formato publicable)
    usando GenomeDiagram de BioPython y ReportLab.
    Separa CDS/rRNA en una pista superior y tRNAs en una pista media para evitar colisiones,
    e incluye un eje de escala inferior con marcas cada 1-2 kb.
    Genera result.png (5400x1800 px) y el archivo vectorial complementario result.svg.
    """
    try:
        from Bio.Graphics import GenomeDiagram
        from reportlab.lib import colors
        from reportlab.lib.units import inch

        recs = list(SeqIO.parse(fasta_file, "fasta"))
        if not recs:
            return False

        total_len = len(recs[0].seq)
        title_sample = sample_id or recs[0].id
        title_str = f"Anotación Mitogenoma - {species} ({title_sample})" if species else f"Anotación Mitogenoma - {title_sample}"

        features = []
        with open(bed_file, 'r') as f:
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) >= 6:
                    try:
                        start = int(parts[1])
                        end = int(parts[2])
                        name = parts[3]
                        strand = 1 if parts[5] == '+' else -1
                        features.append((start, end, name, strand))
                    except ValueError:
                        continue

        if not features:
            return False

        gdd = GenomeDiagram.Diagram(title_str, format="linear")

        # Pista 1: CDS (genes proteicos) y rRNA
        track_cds = gdd.new_track(1, height=0.55, greytrack=0, scale=0, name="CDS / rRNA")
        set_cds = track_cds.new_set()

        # Pista 2: tRNA
        track_trna = gdd.new_track(2, height=0.45, greytrack=0, scale=0, name="tRNA")
        set_trna = track_trna.new_set()

        # Pista 3: Eje de escala (marcas cada 1000 pb y números cada 2000 pb)
        track_scale = gdd.new_track(
            3,
            start=0,
            end=total_len,
            height=0.2,
            scale=1,
            scale_ticks=1,
            scale_largetick_interval=2000,
            scale_smalltick_interval=1000,
            scale_largetick_labels=1,
            scale_fontsize=9,
            scale_fontangle=0,
            axis_labels=0,
            greytrack=0
        )

        for start, end, name, strand in features:
            lname = name.lower()
            if lname.startswith("trn"):
                color = colors.HexColor("#2ca02c")
                feat_set = set_trna
                sigil = "ARROW"
                lbl_size = 8.5
                lbl_angle = 90
                arr_height = 0.75
            elif lname.startswith("rrn"):
                color = colors.HexColor("#ff7f0e")
                feat_set = set_cds
                sigil = "ARROW"
                lbl_size = 10.5
                lbl_angle = 0
                arr_height = 0.85
            else:
                color = colors.HexColor("#1f77b4")
                feat_set = set_cds
                sigil = "ARROW"
                lbl_size = 11.0
                lbl_angle = 0
                arr_height = 0.85

            if start > end:
                feat1 = SeqFeature(FeatureLocation(start, total_len, strand=strand))
                feat_set.add_feature(feat1, color=color, sigil="BOX", arrowshaft_height=arr_height, label=False)
                feat2 = SeqFeature(FeatureLocation(0, end, strand=strand))
                feat_set.add_feature(
                    feat2, color=color, sigil=sigil, arrowshaft_height=arr_height,
                    label=True, label_size=lbl_size, label_angle=lbl_angle,
                    label_position="middle", name=" " + name
                )
            else:
                feat = SeqFeature(FeatureLocation(start, end, strand=strand))
                feat_set.add_feature(
                    feat, color=color, sigil=sigil, arrowshaft_height=arr_height,
                    label=True, label_size=lbl_size, label_angle=lbl_angle,
                    label_position="middle", name=" " + name
                )

        gdd.draw(
            format="linear",
            pagesize=(18 * inch, 6 * inch),
            fragments=1,
            start=0,
            end=total_len,
            tracklines=0
        )
        out_png = os.path.join(output_dir, "result.png")
        out_svg = os.path.join(output_dir, "result.svg")
        gdd.write(out_png, "PNG", dpi=300)
        gdd.write(out_svg, "SVG")
        print(f"Diagramas de alta resolución generados exitosamente: {out_png} y {out_svg}", file=sys.stderr)
        return True
    except Exception as e:
        print(f"Aviso: Error renderizando diagrama mejorado de MITOS: {e}", file=sys.stderr)
        return False

def parse_gff_attributes(attr_str):
    attrs = {}
    for part in attr_str.split(';'):
        part = part.strip()
        if not part:
            continue
        if '=' in part:
            k, v = part.split('=', 1)
            attrs[k.strip()] = v.strip()
    return attrs

def convert_gff_to_gb(fasta_file, gff_file, gb_output, sample_id=None, species=None, srr=None):
    try:
        records = {rec.id: rec for rec in SeqIO.parse(fasta_file, "fasta")}
    except Exception as e:
        print(f"Error cargando FASTA para conversión GB: {e}", file=sys.stderr)
        return False
        
    for rec in records.values():
        rec.annotations["molecule_type"] = "DNA"
        rec.annotations["topology"] = "circular"
        rec.features = []

        rec_species = species
        rec_srr = srr
        if not rec_species and rec.description:
            org_match = re.search(r'\[organism=([^\]]+)\]', rec.description)
            if org_match:
                rec_species = org_match.group(1).strip()
        if not rec_srr and rec.description:
            iso_match = re.search(r'\[isolate=([^\]]+)\]', rec.description)
            if iso_match:
                rec_srr = iso_match.group(1).strip()

        # Solo renombrar rec.id a sample_id en ensambles unipartitos (preservar IDs únicos en multipartitos)
        if sample_id and len(records) == 1:
            rec.id = sample_id
            rec.name = sample_id[:16]
        else:
            rec.name = rec.id[:16]

        if rec_species:
            if rec_srr:
                rec.description = f"{rec_species} ({rec_srr}) mitochondrion, complete genome"
            else:
                rec.description = f"{rec_species} mitochondrion, complete genome"
            rec.annotations["organism"] = rec_species
            rec.annotations["source"] = rec_species

        # Pre-seed source feature
        source_qualifiers = {
            "mol_type": ["genomic DNA"],
            "organelle": ["mitochondrion"]
        }
        if rec_species:
            source_qualifiers["organism"] = [rec_species]
        if rec_srr:
            source_qualifiers["isolate"] = [rec_srr]
        rec.features.append(SeqFeature(FeatureLocation(0, len(rec.seq), strand=1), type="source", qualifiers=source_qualifiers))
        
    if os.path.exists(gff_file) and os.path.getsize(gff_file) > 0:
        with open(gff_file, 'r') as f:
            for line in f:
                if line.startswith('#') or not line.strip():
                    continue
                parts = line.strip().split('\t')
                if len(parts) < 9:
                    continue
                    
                seqid = parts[0]
                feature_type = parts[2]
                try:
                    start = int(parts[3]) - 1
                    end = int(parts[4])
                except ValueError:
                    continue
                
                strand = 1 if parts[6] == '+' else (-1 if parts[6] == '-' else 0)
                attrs = parse_gff_attributes(parts[8])
                
                if seqid not in records:
                    if len(records) == 1:
                        seqid = list(records.keys())[0]
                    else:
                        continue
                        
                name = attrs.get('Name') or attrs.get('gene') or attrs.get('ID') or feature_type
                product = attrs.get('product') or attrs.get('Note') or attrs.get('note') or name
                rec_len = len(records[seqid].seq)
                if start < 0 or end <= 0 or start >= rec_len:
                    continue
                end_clamped = min(end, rec_len)
                if start < end_clamped:
                    location = FeatureLocation(start, end_clamped, strand=strand)
                else:
                    # Feature circular que cruza el origen
                    from Bio.SeqFeature import CompoundLocation
                    p_hi = FeatureLocation(start, rec_len, strand=strand)
                    p_lo = FeatureLocation(0, end_clamped, strand=strand)
                    location = CompoundLocation([p_lo, p_hi] if strand == -1 else [p_hi, p_lo])
                
                gb_type = feature_type
                if gb_type.lower() == 'gene':
                    # Feature gene
                    records[seqid].features.append(SeqFeature(location, type='gene', qualifiers={'gene': [name], 'note': [product]}))
                    # Feature CDS solo para genes codificantes (excluye tRNAs/rRNAs)
                    if not any(x in name.lower() for x in ('trn', 'rrn', '12s', '16s')):
                        records[seqid].features.append(SeqFeature(location, type='CDS', qualifiers={'gene': [name], 'product': [product]}))
                else:
                    if gb_type.lower() == 'trna':
                        gb_type = 'tRNA'
                    elif gb_type.lower() == 'rrna':
                        gb_type = 'rRNA'
                    elif gb_type.lower() == 'cds':
                        gb_type = 'CDS'
                        
                    qualifiers = {'gene': [name]}
                    if gb_type in ('tRNA', 'rRNA', 'CDS'):
                        qualifiers['product'] = [product]
                    else:
                        qualifiers['note'] = [product]
                        
                    feature = SeqFeature(location, type=gb_type, qualifiers=qualifiers)
                    records[seqid].features.append(feature)
                
    try:
        with open(gb_output, 'w') as out:
            SeqIO.write(list(records.values()), out, "genbank")
        return True
    except Exception as e:
        print(f"Error escribiendo GenBank: {e}", file=sys.stderr)
        return False

def parallel_singleblastx(seqfile, code, outputdir, refdir, threads=4):
    from mitos import util
    prot_path = os.path.join(refdir, "featureProt")
    prot_files = glob.glob(os.path.join(prot_path, "*.fas"))
    os.makedirs(os.path.join(outputdir, "blast", "prot"), exist_ok=True)
    
    def _run_one(f):
        gene_name = os.path.splitext(os.path.basename(f))[0]
        outfile = os.path.join(outputdir, "blast", "prot", f"{os.path.basename(seqfile)}.{gene_name}.blast")
        if os.path.exists(outfile) and os.path.getsize(outfile) > 0:
            return
        param = [
            "-query_gencode", str(code),
            "-db", f,
            "-outfmt", "6",
            "-seg", "no",
            "-num_alignments", "1000000000",
            "-out", outfile
        ]
        cmd = ["blastx", "-query", seqfile] + param
        out, err = util.execute(cmd)

    max_workers = min(threads, len(prot_files)) if prot_files else 1
    t0 = time.time()
    print(f"[PARALLEL BLASTX] Ejecutando {len(prot_files)} genes con {max_workers} workers concurrentes...", file=sys.stderr)
    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as executor:
        list(executor.map(_run_one, prot_files))
    print(f"[PARALLEL BLASTX] Completado en {time.time() - t0:.2f} s", file=sys.stderr)

def parallel_singleblastn(seqfile, outputdir, refdir, threads=4):
    from mitos import util
    nuc_path = os.path.join(refdir, "featureNuc")
    nuc_files = glob.glob(os.path.join(nuc_path, "*.fas"))
    os.makedirs(os.path.join(outputdir, "blast", "nuc"), exist_ok=True)
    
    def _run_one(f):
        gene_name = os.path.splitext(os.path.basename(f))[0]
        outfile = os.path.join(outputdir, "blast", "nuc", f"{os.path.basename(seqfile)}.{gene_name}.blast")
        if os.path.exists(outfile) and os.path.getsize(outfile) > 0:
            return
        param = [
            "-db", f,
            "-outfmt", "6",
            "-task", "blastn",
            "-reward", "1",
            "-penalty", "-1",
            "-gapopen", "1",
            "-gapextend", "2",
            "-word_size", "9",
            "-soft_masking", "true",
            "-dust", "yes",
            "-num_alignments", "1000000000",
            "-out", outfile
        ]
        cmd = ["blastn", "-query", seqfile] + param
        out, err = util.execute(cmd)

    max_workers = min(threads, len(nuc_files)) if nuc_files else 1
    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as executor:
        list(executor.map(_run_one, nuc_files))

def parallel_mitfi_cmsearch(
    seqfile,
    outpath,
    code,
    refdir,
    evalue,
    sensitive,
    length,
    gl=True,
    RNAlist=None,
    trna=True,
    rrna=True,
    ori=True,
    intron=True,
    trnaovl=10,
    rrnaovl=10,
    threads=4
):
    from mitos import feature, mito, trna, util, mitfi
    from mitos.mitfi import InfernalException

    cmsargs = ["cmsearch", "--cpu", "1"]
    cmsargs.append("--notextw")
    cmsargs += ["--smxsize", "80000"]
    if not sensitive:
        cmsargs.append("--noF4b")

    mitfipath = os.path.join(os.path.dirname(mitfi.__file__), "parser", "mitfi_import.jar")
    mitfficodepath = os.path.join(os.path.dirname(mitfi.__file__), "parser", "mitfiGeneticCodes")
    mitfiargs = ["java", "-jar", mitfipath]

    cmsargs += ["-E", "%e" % (evalue)]
    mitfiargs += [
        "-code", str(code),
        "-codefile", mitfficodepath,
        "-structure",
        "-genome", seqfile,
        "-glength", str(length),
        "-evalue", str(evalue),
    ]

    if gl:
        mitfiargs += ["-method", "g"]
        cmsargs += ["-g"]
    else:
        mitfiargs += ["-method", "l"]

    files = []
    if RNAlist is not None:
        for r in RNAlist:
            p = os.path.join(refdir, "ncRNA", f"{r}.cm")
            if os.path.exists(p):
                files.append(p)
    else:
        files += glob.glob(os.path.join(refdir, "ncRNA", "*.cm"))
    files.sort()

    if len(files) == 0:
        raise Exception(f"No models found in {refdir}")

    mitfi_spec = {
        "rRNA": ["-overlap", str(rrnaovl), "-ribosomal"],
        "tRNA": ["-overlap", str(trnaovl)],
        "rep_origin": ["-overlap", str(trnaovl), "-ribosomal"],
        "intron": ["-overlap", str(trnaovl), "-ribosomal"]
    }

    tasks = []
    for m in files:
        ms = os.path.splitext(os.path.basename(m))[0]
        outfile = os.path.join(outpath, f"{os.path.basename(seqfile)}_{ms}.cmout")

        cmsargssen = []
        if sensitive:
            if ms.startswith("rrn"):
                cmsargssen.append("--nohmm")
            else:
                cmsargssen.append("--max")

        if ms.startswith("rrn") and rrna:
            mitfi_spec["rRNA"] += ["-in", outfile]
        elif ms.startswith("trn") and trna:
            mitfi_spec["tRNA"] += ["-in", outfile]
        elif ms.startswith("OL") and ori:
            mitfi_spec["rep_origin"] += ["-in", outfile]
        elif ms.startswith("Intron") and intron:
            mitfi_spec["intron"] += ["-in", outfile]
        else:
            continue

        tasks.append((m, cmsargs + cmsargssen, outfile))

    def _run_one_cm(task):
        m, full_args, outfile = task
        if os.path.exists(outfile) and os.path.getsize(outfile) > 0:
            return
        out, err = util.execute(full_args + [m, seqfile], InfernalException)
        with open(outfile, "wb") as f:
            f.write(out)

    t0 = time.time()
    max_workers = min(threads, len(tasks)) if tasks else 1
    print(f"[PARALLEL CMSEARCH] Ejecutando {len(tasks)} modelos ncRNA concurrentes (--cpu 1 c/u, {max_workers} workers)...", file=sys.stderr)
    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as executor:
        list(executor.map(_run_one_cm, tasks))
    print(f"[PARALLEL CMSEARCH] Búsquedas de ARN completadas en {time.time() - t0:.2f} s", file=sys.stderr)

    # Correr parser mitfi
    for t in mitfi_spec:
        if mitfi_spec[t].count("-in") == 0:
            continue
        out, err = util.execute(mitfiargs + mitfi_spec[t], InfernalException)
        with open(os.path.join(outpath, f"{os.path.basename(seqfile)}_{t}out.nc"), "wb") as f:
            f.write(out)

def run_mitos_single(
    fasta_path,
    gencode,
    refdir,
    refseqver,
    outdir,
    threads=4,
    finovl=80,
    cutoff=0.4,
    maxtrnaovl=15,
    ncbicode=True,
    sensitive=True,
):
    try:
        import mitos.update as mitos_update
        import mitos.blast
        import mitos.mitfi
        from mitos.scripts import runmitos

        # Monkey-patch para paralelizar BLAST conservando Infernal mononúcleo
        mitos_update.singleblastx = lambda seqfile, code, outputdir, refdir: parallel_singleblastx(
            seqfile, code, outputdir, refdir, threads=threads
        )
        mitos_update.singleblastn = lambda seqfile, outputdir, refdir: parallel_singleblastn(
            seqfile, outputdir, refdir, threads=threads
        )
        mitos.blast.update.singleblastx = mitos_update.singleblastx
        mitos.blast.update.singleblastn = mitos_update.singleblastn
        runmitos.blast.update.singleblastx = mitos_update.singleblastx
        runmitos.blast.update.singleblastn = mitos_update.singleblastn

        # Monkey-patch para paralelizar cmsearch (Infernal) a nivel de modelos ncRNA con --cpu 1 c/u
        mitos.mitfi.cmsearch = lambda seqfile, outpath, code, refdir, evalue, sensitive, length, gl=True, RNAlist=None, trna=True, rrna=True, ori=True, intron=True, trnaovl=10, rrnaovl=10: parallel_mitfi_cmsearch(
            seqfile, outpath, code, refdir, evalue, sensitive, length, gl=gl, RNAlist=RNAlist, trna=trna, rrna=rrna, ori=ori, intron=intron, trnaovl=trnaovl, rrnaovl=rrnaovl, threads=threads
        )
        runmitos.mitfi.cmsearch = mitos.mitfi.cmsearch

        old_argv = list(sys.argv)
        mitos_cli_args = [
            "runmitos.py",
            "-i", os.path.abspath(fasta_path),
            "-c", str(gencode),
            "-o", os.path.abspath(outdir),
            "-r", refseqver,
            "--refdir", os.path.abspath(refdir),
            "--finovl", str(finovl),
            "--cutoff", str(cutoff),
            "--maxtrnaovl", str(maxtrnaovl)
        ]
        if ncbicode:
            mitos_cli_args.append("--ncbicode")
        if sensitive:
            mitos_cli_args.append("--sensitive")

        sys.argv = mitos_cli_args
        print(f"Ejecutando runmitos con paralelización BLAST y cmsearch ({threads} hilos, finovl={finovl}, cutoff={cutoff}, maxtrnaovl={maxtrnaovl}, ncbicode={ncbicode}, sensitive={sensitive})...", file=sys.stderr)
        try:
            runmitos.main()
            return True
        finally:
            sys.argv = old_argv
    except Exception as e:
        print(f"Aviso: Invocación en memoria de runmitos falló ({e}), recurriendo a subprocess...", file=sys.stderr)
        exe = "runmitos.py" if shutil.which("runmitos.py") else "runmitos"
        cmd = [
            exe,
            "-i", os.path.abspath(fasta_path),
            "-c", str(gencode),
            "-o", os.path.abspath(outdir),
            "-r", refseqver,
            "--refdir", os.path.abspath(refdir),
            "--finovl", str(finovl),
            "--cutoff", str(cutoff),
            "--maxtrnaovl", str(maxtrnaovl)
        ]
        if ncbicode:
            cmd.append("--ncbicode")
        if sensitive:
            cmd.append("--sensitive")
        print(f"Ejecutando: {' '.join(cmd)}", file=sys.stderr)
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            print(f"Error de {exe}:\n{res.stderr}", file=sys.stderr)
            return False
        return True

def _run_mitos_contig_worker(args_tuple):
    """Worker de nivel superior (picklable) para ProcessPoolExecutor: aísla sys.argv y monkey-patches por proceso."""
    (rec_fasta, gencode, refdir, refseqver, rec_out, threads_per_contig,
     finovl, cutoff, maxtrnaovl, ncbicode, sensitive) = args_tuple
    ok = run_mitos_single(
        rec_fasta,
        gencode,
        refdir,
        refseqver,
        rec_out,
        threads=threads_per_contig,
        finovl=finovl,
        cutoff=cutoff,
        maxtrnaovl=maxtrnaovl,
        ncbicode=ncbicode,
        sensitive=sensitive,
    )
    return rec_out, ok


def main():
    # Parámetros por omisión optimizados para nematodos (Prueba 1)
    finovl = int(os.environ.get("MITOS_FINOVL", 80))
    cutoff = float(os.environ.get("MITOS_CUTOFF", 0.4))
    maxtrnaovl = int(os.environ.get("MITOS_MAXTRNAOVL", 15))
    ncbicode = os.environ.get("MITOS_NCBICODE", "true").lower() in ("true", "1", "yes")
    sensitive = os.environ.get("MITOS_SENSITIVE", "true").lower() in ("true", "1", "yes")

    # Extraer flags opcionales si se pasan explícitamente en la línea de comandos
    cli_pos_args = []
    i = 1
    while i < len(sys.argv):
        arg = sys.argv[i]
        if arg == "--finovl" and i + 1 < len(sys.argv):
            finovl = int(sys.argv[i + 1])
            i += 2
        elif arg == "--cutoff" and i + 1 < len(sys.argv):
            cutoff = float(sys.argv[i + 1])
            i += 2
        elif arg == "--maxtrnaovl" and i + 1 < len(sys.argv):
            maxtrnaovl = int(sys.argv[i + 1])
            i += 2
        elif arg == "--ncbicode":
            ncbicode = True
            i += 1
        elif arg == "--no-ncbicode":
            ncbicode = False
            i += 1
        elif arg == "--sensitive":
            sensitive = True
            i += 1
        elif arg == "--no-sensitive":
            sensitive = False
            i += 1
        else:
            cli_pos_args.append(arg)
            i += 1

    if len(cli_pos_args) < 5:
        sys.exit("Uso: run_mitos_annotation.py <input_fasta> <gencode> <refdir> <refseqver> <output_dir> [threads] [sample_id] [species] [srr] [--finovl 80] [--cutoff 0.4] [--maxtrnaovl 15] [--ncbicode] [--sensitive]")
        
    input_fasta = cli_pos_args[0]
    gencode = cli_pos_args[1]
    refdir = cli_pos_args[2]
    refseqver = cli_pos_args[3]
    output_dir = cli_pos_args[4]
    threads = int(cli_pos_args[5]) if len(cli_pos_args) > 5 else (os.cpu_count() or 4)
    sample_id = cli_pos_args[6] if len(cli_pos_args) > 6 else ""
    species = cli_pos_args[7] if len(cli_pos_args) > 7 else ""
    srr = cli_pos_args[8] if len(cli_pos_args) > 8 else ""
    
    os.makedirs(output_dir, exist_ok=True)
    
    if not os.path.exists(input_fasta) or os.path.getsize(input_fasta) == 0:
        print("ADVERTENCIA: Archivo de entrada vacío o inexistente. Creando anotaciones vacías.", file=sys.stderr)
        for name in ["result.gff", "result.bed", "result.seq", "result.gb", "result.faa"]:
            with open(os.path.join(output_dir, name), 'w') as f:
                pass
        sys.exit(0)
        
    try:
        records = list(SeqIO.parse(input_fasta, "fasta"))
    except Exception as e:
        sys.exit(f"ERROR: No se pudo parsear el archivo FASTA: {e}")
        
    if not records:
        print("ADVERTENCIA: No se encontraron secuencias en el FASTA. Creando anotaciones vacías.", file=sys.stderr)
        for name in ["result.gff", "result.bed", "result.seq", "result.gb", "result.faa"]:
            with open(os.path.join(output_dir, name), 'w') as f:
                pass
        sys.exit(0)
        
    if not os.path.isdir(os.path.join(refdir, refseqver)):
        sys.exit(f"ERROR: Base de datos MITOS2 no encontrada en '{os.path.join(refdir, refseqver)}'. Verifica --mitos_refdir y --mitos_refseqver.")

    if len(records) == 1:
        print(f"Procesando ensamble de molécula única con {threads} hilos...", file=sys.stderr)
        ok = run_mitos_single(
            input_fasta,
            gencode,
            refdir,
            refseqver,
            output_dir,
            threads=threads,
            finovl=finovl,
            cutoff=cutoff,
            maxtrnaovl=maxtrnaovl,
            ncbicode=ncbicode,
            sensitive=sensitive,
        )
        if not ok:
            sys.exit("ERROR: MITOS2 falló durante la anotación de la secuencia única.")
        for name in ["result.gff", "result.bed", "result.seq", "result.faa"]:
            p = os.path.join(output_dir, name)
            if not os.path.exists(p):
                with open(p, 'w') as f:
                    pass
    else:
        print(f"Procesando múltiples moléculas ({len(records)})...", file=sys.stderr)
        temp_dir = os.path.join(output_dir, "temp_split")
        os.makedirs(temp_dir, exist_ok=True)
        
        gffs = []
        beds = []
        seqs = []
        faas = []

        # Para multipartito, asignar procesos aislados (evita carrera sobre sys.argv y monkey-patches globales)
        workers_contigs = min(threads, len(records))
        threads_per_contig = max(1, threads // workers_contigs)

        worker_tasks = []
        for idx, rec in enumerate(records):
            rec_fasta = os.path.join(temp_dir, f"rec_{idx}.fasta")
            rec_out = os.path.join(temp_dir, f"rec_{idx}_out")
            os.makedirs(rec_out, exist_ok=True)
            SeqIO.write(rec, rec_fasta, "fasta")
            print(f"Preparando anotación de secuencia {rec.id} ({idx+1}/{len(records)})...", file=sys.stderr)
            worker_tasks.append((
                rec_fasta, gencode, refdir, refseqver, rec_out, threads_per_contig,
                finovl, cutoff, maxtrnaovl, ncbicode, sensitive
            ))

        print(f"Anotando {len(records)} contigs en procesos aislados ({workers_contigs} workers)...", file=sys.stderr)
        with concurrent.futures.ProcessPoolExecutor(max_workers=workers_contigs) as executor:
            results = list(executor.map(_run_mitos_contig_worker, worker_tasks))

        rec_outs = [r[0] for r in results]
        if not any(r[1] for r in results):
            sys.exit("ERROR: MITOS2 falló en todos los contigs del ensamble multipartito.")
            
        for rec_out in rec_outs:
            gff_path = os.path.join(rec_out, "result.gff")
            bed_path = os.path.join(rec_out, "result.bed")
            seq_path = os.path.join(rec_out, "result.seq")
            faa_path = os.path.join(rec_out, "result.faa")
            
            if os.path.exists(gff_path): gffs.append(gff_path)
            if os.path.exists(bed_path): beds.append(bed_path)
            if os.path.exists(seq_path): seqs.append(seq_path)
            if os.path.exists(faa_path): faas.append(faa_path)

            # Consolidar plots de contigs individuales
            rec_plots = os.path.join(rec_out, "plots")
            if os.path.exists(rec_plots) and os.path.isdir(rec_plots):
                out_plots = os.path.join(output_dir, "plots")
                os.makedirs(out_plots, exist_ok=True)
                for plot_file in os.listdir(rec_plots):
                    src_p = os.path.join(rec_plots, plot_file)
                    dst_p = os.path.join(out_plots, plot_file)
                    if os.path.isfile(src_p) and not os.path.exists(dst_p):
                        shutil.copy2(src_p, dst_p)
            
        with open(os.path.join(output_dir, "result.gff"), 'w') as out_gff:
            out_gff.write("##gff-version 3\n")
            for f in gffs:
                with open(f, 'r') as infile:
                    for line in infile:
                        if not line.startswith('#'):
                            out_gff.write(line)
                            
        with open(os.path.join(output_dir, "result.bed"), 'w') as out_bed:
            for f in beds:
                with open(f, 'r') as infile:
                    out_bed.write(infile.read())
                    
        with open(os.path.join(output_dir, "result.seq"), 'w') as out_seq:
            for f in seqs:
                with open(f, 'r') as infile:
                    out_seq.write(infile.read())
                    out_seq.write("\n")
                    
        with open(os.path.join(output_dir, "result.faa"), 'w') as out_faa:
            for f in faas:
                with open(f, 'r') as infile:
                    out_faa.write(infile.read())
                    
        shutil.rmtree(temp_dir, ignore_errors=True)
        
    print("Convirtiendo anotaciones GFF a formato GenBank (.gb)...", file=sys.stderr)
    gb_file = os.path.join(output_dir, "result.gb")
    gff_file = os.path.join(output_dir, "result.gff")
    
    convert_gff_to_gb(input_fasta, gff_file, gb_file, sample_id=sample_id, species=species, srr=srr)
    
    # Formatear encabezados de result.faa si está disponible
    faa_file = os.path.join(output_dir, "result.faa")
    if os.path.exists(faa_file) and os.path.getsize(faa_file) > 0:
        try:
            formatted_lines = []
            with open(faa_file, "r") as f_in:
                for line in f_in:
                    if line.startswith(">"):
                        hdr = line[1:].strip()
                        parts = [p.strip() for p in hdr.split(";")]
                        gene_name = parts[-1] if len(parts) >= 4 else parts[0]
                        coords = parts[1] if len(parts) >= 2 else ""
                        strand = parts[2] if len(parts) >= 3 else ""
                        sid = f"{sample_id}_{gene_name}" if sample_id else gene_name
                        desc = [f"[gene={gene_name}]"]
                        if species:
                            desc.append(f"[organism={species}]")
                        if coords:
                            desc.append(f"[location={coords}]")
                        if strand:
                            desc.append(f"[strand={strand}]")
                        desc_str = " ".join(desc)
                        formatted_lines.append(f">{sid} {desc_str}\n")
                    else:
                        formatted_lines.append(line)
            with open(faa_file, "w") as f_out:
                f_out.writelines(formatted_lines)
            print("Encabezados de result.faa formateados con metadatos del genoma.", file=sys.stderr)
        except Exception as e:
            print(f"Aviso: No se pudieron reformatear los encabezados de result.faa: {e}", file=sys.stderr)

    # Generar visualizaciones lineales de alta resolución (300 DPI) reemplazando result.png y agregando result.svg
    bed_file = os.path.join(output_dir, "result.bed")
    if os.path.exists(bed_file) and os.path.getsize(bed_file) > 0:
        print("Renderizando diagrama lineal de anotación de alta resolución (300 DPI)...", file=sys.stderr)
        render_highres_mitos_plot(input_fasta, bed_file, output_dir, sample_id=sample_id, species=species)

    print("Proceso de anotación completado.", file=sys.stderr)

if __name__ == '__main__':
    main()
