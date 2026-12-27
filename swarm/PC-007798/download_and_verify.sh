#!/usr/bin/env bash
# Reproduce all raw dataset and phylogeny downloads for PC-007798 and verify SHA-256 checksums.
set -euo pipefail

DEST="${1:-.tmp/PC-007798/data}"
mkdir -p "$DEST/anage"

echo "Downloading AnAge Build 15..."
curl -fL -A "Mozilla/5.0" "https://genomics.senescence.info/species/dataset.zip" -o "$DEST/anage.zip"
unzip -o "$DEST/anage.zip" -d "$DEST/anage/" >/dev/null

echo "Downloading PanTHERIA 1.0 (WR05)..."
curl -fL -A "Mozilla/5.0" "https://esapubs.org/archive/ecol/E090/184/PanTHERIA_1-0_WR05_Aug2008.txt" -o "$DEST/pantheria.txt"

echo "Downloading Genoud et al. (2018) mammalian BMR table via PMC10208811 (NCBI PMC OA S3)..."
curl -fL "https://pmc-oa-opendata.s3.amazonaws.com/PMC10208811.1/zookeys-1148-001_article-93458__-s001.xlsx" -o "$DEST/genoud_2018.xlsx"

echo "Downloading Griebeler & Werner (2016) Tables S1-S20 via PMC5167101 (NCBI PMC OA S3)..."
curl -fL "https://pmc-oa-opendata.s3.amazonaws.com/PMC5167101.1/ECE3-6-8352-s001.docx" -o "$DEST/griebeler_s001.docx"

echo "Downloading Upham, Esselstyn & Jetz (2019) MCC mammal tree..."
curl -fL "https://raw.githubusercontent.com/n8upham/MamPhy_v1/master/_DATA/MamPhy_fullPosterior_BDvr_Completed_5911sp_topoCons_NDexp_MCC_v2_target.tre" -o "$DEST/upham2019_mcc.tre"

echo "Downloading Alvarez-Carretero et al. (2022) 4,705-species mammal timetree..."
curl -fL "https://raw.githubusercontent.com/sabifo4/mammals_dating/main/02_SeqBayes_S2/03_Generate_final_mammal_tree/4705sp.tree" -o "$DEST/alvarez2022_4705sp.tree"

echo "Verifying SHA-256 checksums..."
sha256sum -c <<EOF
98867969fbd4d0bed6bab415c2715bb19079dbd7f92bdc26e5961856aa1c1519  $DEST/anage/anage_data.txt
36e64314cae0394a966a63b949504d1975ac5c5629e05e36c1b139b3348f044a  $DEST/pantheria.txt
dd95fe4556d1308503145482dfc5639134161cbdb67bdd0ff3d105695a137753  $DEST/genoud_2018.xlsx
25fdd9f912baae3f464679d999586760000a79546ceb15738875ea5813a97a36  $DEST/griebeler_s001.docx
480017aa53a786858d455c5881db7f2d1eeea9f8a174d7e4ff498a1c55745d3f  $DEST/upham2019_mcc.tre
c2914c4f99742bdabd58c17d89ebb9b67b34f0d3c1dd8c8caf35ee1a33f85aa  $DEST/alvarez2022_4705sp.tree
EOF
echo "All downloads verified."
