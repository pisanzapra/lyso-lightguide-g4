#!/bin/bash
# build/ klasorunde calistir:  bash ../run_distance.sh
# Kaynak-kristal mesafesini 10, 20, 30, 40 cm yapar (makroda kaynak z konumu kaydirilir),
# her mesafede sinyal veren olay sayisini sayar ve N*d^2 degerini yazar.
# Kilavuz kalinligi varsayilan 1 mm.

rm -f ../distance_results.txt
for extra in 0 10 20 30; do
  d=$((10+extra))
  sed "s|^/gps/pos/centre 0 0 0 cm|/gps/pos/centre 0 0 -${extra} cm|" ../run_data_100k_fast.mac > ../run_dist_${d}cm.mac
  echo "=== Mesafe ${d} cm kosuluyor ($(date +%H:%M:%S)) ==="
  ./sipm ../run_dist_${d}cm.mac > /dev/null 2>&1
  mv SiPM_Output.root SiPM_Output_dist_${d}cm.root
  n=$(root -l -b -q "../analyze_control_v2.C(\"SiPM_Output_dist_${d}cm.root\")" 2>&1 | grep "Olay sayisi" | grep -o '[0-9]*$')
  echo "$d $n" >> ../distance_results.txt
done

echo "--- SONUC ---"
awk '{printf "d = %2d cm   N = %6d   N*d^2 = %.0f\n", $1, $2, $2*$1*$1}' ../distance_results.txt
echo "N*d^2 yaklasik sabitse ters kare yasasi saglaniyor."
