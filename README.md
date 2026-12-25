# lyso-lightguide-g4

İTÜ Radyasyon Fiziği dersi projesi. PET dedektöründe pleksiglas ışık kılavuzunun kalınlığı değişince enerji çözünürlüğü ve kristallerin birbirinden ayrılması nasıl değişiyor, bunu Geant4 ile inceledim.

Model: 8x8 LYSO kristal (2.8x2.8x21 mm), arkasında 8x8 SiPM. Kaynak Na-22 gibi 511 ve 1275 keV gama. Kılavuz 0.25, 0.5, 1 ve 2 mm.

Işık verimini hız için %10'a indirdim, SiPM verimi yok. Sayılar kalınlıklar arası kıyas içindir.

Sunum: https://pisanzapra.github.io/lyso-lightguide-g4/

Klasörler: `simulasyon` (dedektör ve betikler), `analiz` (ROOT makroları), `sunum`, `rehber`.
