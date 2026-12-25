#!/bin/bash
# build/ klasorunde calistir:  bash ../run_scan.sh
# Her kilavuz kalinligi icin: koştur -> dosyayi yeniden adlandir -> analiz et (grafikler ../outputs'a kaydolur)

for mm in 0.25 1 2; do
  tag=${mm/./p}mm
  echo "=== Kilavuz ${mm} mm kosuluyor ==="
  GUIDE_MM=$mm ./sipm ../run_data_100k_fast.mac > /dev/null 2>&1
  mv SiPM_Output.root SiPM_Output_f_${tag}.root
done

for tag in 0p25mm 0p5mm 1mm 2mm; do
  echo "=== Analiz: ${tag} ==="
  root -l -b -q "../analyze_v2.C(\"SiPM_Output_f_${tag}.root\",\"_${tag}\")" 2>&1 | grep -E "Analiz|calib_factor|511 piki|UYARI"
done
echo "BITTI. Grafikler: ../outputs/"
