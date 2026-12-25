#!/bin/bash
# build/ klasorunde calistir:  bash ../run_1M.sh
# 1 mm ve 2 mm kilavuz icin 1 milyon atis kosar, sonra analiz eder.

sed 's/beamOn 100000/beamOn 1000000/' ../run_data_100k_fast.mac > ../run_data_1M_fast.mac
grep beamOn ../run_data_1M_fast.mac

for mm in 1 2; do
  tag=${mm}mm
  echo "=== ${mm} mm, 1M atis kosuluyor ($(date +%H:%M:%S)) ==="
  GUIDE_MM=$mm ./sipm ../run_data_1M_fast.mac > /dev/null 2>&1
  mv SiPM_Output.root SiPM_Output_f1M_${tag}.root
done

for tag in 1mm 2mm; do
  echo "=== Analiz: 1M ${tag} ==="
  root -l -b -q "../analyze_v2.C(\"SiPM_Output_f1M_${tag}.root\",\"_1M_${tag}\")" 2>&1 | grep -E "Analiz|Ham toplam|calib_factor|511 piki|Flood olcutu|UYARI"
done
echo "BITTI ($(date +%H:%M:%S)). Grafikler: ../outputs/"
