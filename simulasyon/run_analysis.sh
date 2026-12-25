#!/bin/bash
# build/ klasorunde calistir:  bash ../run_analysis.sh
# Sadece analiz: mevcut SiPM_Output_f_*.root dosyalarini yeniden analiz eder (simulasyon kosmaz).

for tag in 0p25mm 0p5mm 1mm 2mm; do
  echo "=== Analiz: ${tag} ==="
  root -l -b -q "../analyze_v2.C(\"SiPM_Output_f_${tag}.root\",\"_${tag}\")" 2>&1 | grep -E "Analiz|Ham toplam|calib_factor|511 piki|Flood olcutu|UYARI"
done
echo "BITTI. Grafikler: ../outputs/"
