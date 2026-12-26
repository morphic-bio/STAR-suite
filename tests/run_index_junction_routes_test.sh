#!/usr/bin/env bash
set -euo pipefail
# Check that genomeGenerate inserts the junctions of the annotation, whichever
# way the annotation reaches it: a file, a URL or the Flex hybrid reference.
#
# Builds small indexes from a synthetic reference with one two-exon gene, the
# URLs being served from a local port. Self-contained; needs python3.
#
# Usage: tests/run_index_junction_routes_test.sh [--outdir DIR]

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
STAR_BIN="${STAR_BIN:-${ROOT}/core/legacy/source/STAR}"
OUT=""
[[ "${1:-}" == "--outdir" ]] && OUT="$2"
OUT="${OUT:-$(mktemp -d "${TMPDIR:-/tmp}/index_junctions.XXXXXX")}"
mkdir -p "${OUT}/www"
OUT="$(cd "${OUT}" && pwd)"
[[ -x "${STAR_BIN}" ]] || { echo "FAIL: STAR binary not found: ${STAR_BIN}" >&2; exit 1; }

FAILED=0
pass() { echo "PASS: $*"; }
fail() { echo "FAIL: $*"; FAILED=1; }

python3 - "${OUT}/www" <<'PY'
import os, random, sys
out = sys.argv[1]
random.seed(11)
seq = "".join(random.choice("ACGT") for _ in range(20000))
seq = seq[:1200] + "GT" + seq[1202:1998] + "AG" + seq[2000:]
def fasta(path, header):
    with open(os.path.join(out, path), "w") as f:
        f.write(header + "\n")
        for i in range(0, len(seq), 60):
            f.write(seq[i:i + 60] + "\n")
fasta("raw.fa", ">1 dna:chromosome chromosome:GRCh38:1:1:20000:1 REF")
fasta("genome.fa", ">chr1 1")
def gtf(path, exons, version):
    gene = 'gene_id "ENSG00000000001%s"; gene_type "protein_coding"; gene_name "G1"; level 1;' % version
    tr = gene.replace(" gene_type", ' transcript_id "ENST00000000001%s"; gene_type' % version)
    tr += ' transcript_type "protein_coding"; transcript_name "G1-1"; tag "basic";'
    with open(os.path.join(out, path), "w") as f:
        row = "chr1\tHAVANA\t%s\t%d\t%d\t.\t+\t.\t%s\n"
        f.write(row % ("gene", exons[0][0], exons[-1][1], gene))
        f.write(row % ("transcript", exons[0][0], exons[-1][1], tr))
        for s, e in exons:
            f.write(row % ("exon", s, e, tr))
gtf("genes.gtf", [(1001, 1200), (2001, 2200)], ".1")
gtf("plain.gtf", [(1001, 1200), (2001, 2200)], "")
gtf("one_exon.gtf", [(1001, 1200)], ".1")
with open(os.path.join(out, "probes.csv"), "w") as f:
    f.write("#probe_set_file_format=2.0\n#panel_name=synthetic\n#panel_type=predesigned\n#reference_genome=GRCh38\n#reference_version=2020-A\n")
    f.write("gene_id,probe_seq,probe_id,included,region\n")
    f.write("ENSG00000000001,%s,ENSG00000000001|G1|aaaaaaa,TRUE,unspliced\n" % seq[1050:1100])
with open(os.path.join(out, "read.fq"), "w") as f:
    f.write("@r\n%s\n+\n%s\n" % (seq[1170:1200] + seq[2000:2030], "I" * 60))
PY

python3 - "${OUT}/www" "${OUT}/port" <<'PY' &
import functools, http.server, os, sys
class Quiet(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *a): pass
srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Quiet, directory=sys.argv[1]))
with open(sys.argv[2] + ".tmp", "w") as f: f.write(str(srv.server_address[1]))
os.replace(sys.argv[2] + ".tmp", sys.argv[2])
srv.serve_forever()
PY
SERVER=$!
trap 'kill "${SERVER}" 2>/dev/null || true' EXIT
for _ in $(seq 100); do [[ -s "${OUT}/port" ]] && break; sleep 0.1; done
BASE="http://127.0.0.1:$(cat "${OUT}/port")"
W="${OUT}/www"

build() { # name, options...
  local d="${OUT}/$1"; shift
  mkdir -p "${d}"
  "${STAR_BIN}" --runMode genomeGenerate --runThreadN 1 --genomeDir "${d}" --outFileNamePrefix "${d}/" \
    --genomeSAindexNbases 6 --genomeChrBinNbits 12 "$@" > "${d}.log" 2>&1
}
inserted() { awk 'NR==1{print $1}' "${OUT}/$1/sjdbInfo.txt" 2>/dev/null || true; }
expect_one() { # name, options...
  local n="$1"; shift
  build "${n}" "$@" || { fail "${n}: index building stopped (${OUT}/${n}.log)"; tail -5 "${OUT}/${n}.log"; return; }
  [[ "$(inserted "${n}")" == 1 ]] && pass "${n}: one junction inserted" || fail "${n}: junctions inserted: '$(inserted "${n}")', expected 1"
}
same() { # a, b
  local f
  for f in Genome SA SAindex sjdbList.out.tab; do
    cmp -s "${OUT}/$1/${f}" "${OUT}/$2/${f}" || { fail "$1 and $2 differ in ${f}"; return; }
  done
  pass "$1 and $2 are the same index"
}

URLS=(--faUrl "${BASE}/raw.fa" --gtfUrl "${BASE}/genes.gtf" --allUntrustedUrl Yes --autoCksumUpdate Yes)
PLAIN_URLS=(--faUrl "${BASE}/genome.fa" --gtfUrl "${BASE}/plain.gtf" --allUntrustedUrl Yes --autoCksumUpdate Yes)
RAW=(--genomeFastaFiles "${W}/raw.fa" --sjdbGTFfile "${W}/genes.gtf")
FLEX=(--flexGeneProbeSet "${W}/probes.csv")
for overhang in default 50; do
  O=(); [[ "${overhang}" == default ]] || O=(--sjdbOverhang "${overhang}")
  t="_${overhang}"
  expect_one "files${t}"           "${RAW[@]}" --cellrangerStyleIndex Yes "${O[@]}"
  expect_one "files_auto${t}"      "${RAW[@]}" --cellrangerStyleIndex Yes --autoIndex Yes "${O[@]}"
  expect_one "url_auto${t}"        "${URLS[@]}" --cellrangerStyleIndex Yes --autoIndex Yes "${O[@]}"
  expect_one "url${t}"             "${URLS[@]}" --cellrangerStyleIndex Yes "${O[@]}"
  expect_one "url_auto_plain${t}"  "${PLAIN_URLS[@]}" --autoIndex Yes "${O[@]}"
  expect_one "flex_files${t}"      "${RAW[@]}" --cellrangerStyleIndex Yes "${FLEX[@]}" "${O[@]}"
  expect_one "flex_url_auto${t}"   "${URLS[@]}" --cellrangerStyleIndex Yes --autoIndex Yes "${FLEX[@]}" "${O[@]}"
  for x in files_auto url_auto url; do same "files${t}" "${x}${t}"; done
  same "flex_files${t}" "flex_url_auto${t}"
done

# Annotations without junctions, genomes without annotation and transcriptome genomes still build.
build one_exon --faUrl "${BASE}/raw.fa" --gtfUrl "${BASE}/one_exon.gtf" --allUntrustedUrl Yes --autoCksumUpdate Yes --cellrangerStyleIndex Yes --autoIndex Yes \
  && [[ "$(inserted one_exon)" == 0 ]] && pass "single-exon annotation builds" || fail "single-exon annotation"
build no_annotation --genomeFastaFiles "${W}/genome.fa" && [[ ! -e "${OUT}/no_annotation/sjdbInfo.txt" ]] && pass "genome without annotation builds" || fail "genome without annotation"
build transcriptome --genomeType Transcriptome --genomeFastaFiles "${W}/genome.fa" --sjdbGTFfile "${W}/plain.gtf" && pass "transcriptome genome builds" || fail "transcriptome genome"

map() { # index name
  "${STAR_BIN}" --runThreadN 1 --genomeDir "${OUT}/$1" --readFilesIn "${W}/read.fq" --outFileNamePrefix "${OUT}/map_$1." > "${OUT}/map_$1.log" 2>&1
}
annotated() { awk -F'|' '/Annotated \(sjdb\)/{gsub(/[^0-9]/,"",$2); print $2}' "${OUT}/map_$1.Log.final.out"; }
WARNING="does not contain the splice junctions of its annotation"
for x in files_50 url_auto_50; do
  map "${x}" && [[ "$(annotated "${x}")" == 1 ]] && pass "${x}: the spliced read uses the annotated junction" || fail "${x}: annotated splices"
  grep -q "${WARNING}" "${OUT}/map_${x}.log" && fail "${x}: unexpected warning" || pass "${x}: no warning"
done
for x in one_exon no_annotation transcriptome; do
  map "${x}" || fail "${x}: mapping stopped"
  grep -q "${WARNING}" "${OUT}/map_${x}.log" && fail "${x}: unexpected warning" || pass "${x}: no warning"
done

# Rebuilding in a folder that still holds the downloaded and formatted files.
rm "${OUT}/url_auto_50/sjdbInfo.txt" "${OUT}/url_auto_50/sjdbList.out.tab"
expect_one "url_auto_50" "${URLS[@]}" --cellrangerStyleIndex Yes --autoIndex Yes --forceIndex Yes --sjdbOverhang 50
same files_50 url_auto_50

# An index as earlier versions built it: junctions listed, none inserted.
cp -r "${OUT}/no_annotation" "${OUT}/old"
cp "${OUT}/url_auto_50/sjdbList.fromGTF.out.tab" "${OUT}/old/"
map old && grep -q "${WARNING}" "${OUT}/map_old.log" && grep -q "${WARNING}" "${OUT}/map_old.Log.out" && pass "old index: warning when mapping" || fail "old index: no warning when mapping"
build old "${URLS[@]}" --cellrangerStyleIndex Yes --autoIndex Yes && grep -q "${WARNING}" "${OUT}/old.log" && pass "old index: warning when --autoIndex keeps it" || fail "old index: --autoIndex kept it without a warning"
build old "${URLS[@]}" --cellrangerStyleIndex Yes --autoIndex Yes --forceIndex Yes && [[ "$(inserted old)" == 1 ]] && pass "old index: --forceIndex Yes repairs it" || fail "old index: --forceIndex Yes"

[[ "${FAILED}" == 0 ]] && echo "ALL PASSED" || echo "SOME CHECKS FAILED (${OUT})"
exit "${FAILED}"
