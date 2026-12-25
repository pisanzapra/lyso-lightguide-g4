# lyso-lightguide-g4

Işık kılavuzu (pleksiglas) kalınlığının LYSO/SiPM tabanlı PET dedektöründe enerji çözünürlüğüne ve konum ayrışmasına etkisi. Geant4 + ROOT. İTÜ Radyasyon Fiziği dersi projesi.

- Model: 8x8 LYSO (2.8x2.8x21 mm3, 3 mm adım), 8x8 SiPM, bire bir eşleşme, Na-22 benzeri 511 ve 1275 keV gama
- Kılavuz kalınlıkları: 0.25, 0.5, 1, 2 mm
- Ölçütler: 511 keV fotopik FWHM, flood haritasında ayrışan pik sayısı ve pik/vadi

## Klasörler
- `simulasyon/`: detektör tanımı ve çalıştırma betikleri
- `analiz/`: ROOT analiz makroları
- `sunum/`: reveal.js sunumu (tarayıcıda aç)
- `rehber/`: sunum rehberi ve soru-cevap PDF'leri

Not: ışık verimi hız için gerçeğin %10'una indirildi, SiPM foton algılama verimi yok. Sayılar kalınlıklar arası kıyas içindir.

## Sunum
Canlı sürüm: https://pisanzapra.github.io/lyso-lightguide-g4/
(Ok tuşları ile ilerle, `F` tam ekran, `Esc` slayt özeti.)
