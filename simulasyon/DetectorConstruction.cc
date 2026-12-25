/// \file DetectorConstruction.cc
/// \brief SiPM_FastTest: 8x8 LYSO + reflektor + isik kilavuzu + 8x8 SiPM

#include "DetectorConstruction.hh"
#include "G4SDManager.hh"
#include "G4MultiFunctionalDetector.hh"
#include "G4PSEnergyDeposit.hh"
#include "G4Box.hh"
#include "G4Tubs.hh"
#include "G4LogicalVolume.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"
#include "G4VisAttributes.hh"
#include "G4MaterialPropertiesTable.hh"
#include "G4OpticalSurface.hh"
#include "G4LogicalBorderSurface.hh"
#include "G4SDParticleFilter.hh"
#include <vector>
#include <cstdlib>

namespace B1
{

G4VPhysicalVolume* DetectorConstruction::Construct()
{
  G4NistManager* nist = G4NistManager::Instance();
  G4bool checkOverlaps = true;

  // ==============================================================================
  // 0. WORLD
  // ==============================================================================
  G4double world_sizeXY = 100 * cm;
  G4double world_sizeZ  = 150 * cm;
  G4Material* world_mat = nist->FindOrBuildMaterial("G4_AIR");

  G4double photonEnergy[] = { 2.0*eV, 3.5*eV };
  const G4int nEntries = sizeof(photonEnergy)/sizeof(G4double);
  G4double rindexAir[] = { 1.0, 1.0 };
  G4MaterialPropertiesTable* mptAir = new G4MaterialPropertiesTable();
  mptAir->AddProperty("RINDEX", photonEnergy, rindexAir, nEntries);
  world_mat->SetMaterialPropertiesTable(mptAir);

  auto solidWorld = new G4Box("World", 0.5 * world_sizeXY, 0.5 * world_sizeXY, 0.5 * world_sizeZ);
  auto logicWorld = new G4LogicalVolume(solidWorld, world_mat, "World");
  auto physWorld = new G4PVPlacement(nullptr, G4ThreeVector(), logicWorld, "World", nullptr, false, 0, checkOverlaps);

  logicWorld->SetVisAttributes(G4VisAttributes::GetInvisible());

  // ==============================================================================
  // 1. LYSO MALZEME VE OPTIK OZELLIKLER
  // ==============================================================================
  G4Element* Lu = nist->FindOrBuildElement("Lu");
  G4Element* Y  = nist->FindOrBuildElement("Y");
  G4Element* Si = nist->FindOrBuildElement("Si");
  G4Element* O  = nist->FindOrBuildElement("O");

  G4Material* matLYSO = new G4Material("LYSO", 7.1*g/cm3, 4);
  matLYSO->AddElement(Lu, 71*perCent);
  matLYSO->AddElement(Y, 4*perCent);
  matLYSO->AddElement(Si, 7*perCent);
  matLYSO->AddElement(O, 18*perCent);

  G4double rindexLYSO[] = { 1.82, 1.82 };
  G4double absLYSO[] = { 40.*cm, 40.*cm };

  G4MaterialPropertiesTable* mptLYSO = new G4MaterialPropertiesTable();
  mptLYSO->AddProperty("RINDEX", photonEnergy, rindexLYSO, nEntries);
  mptLYSO->AddProperty("ABSLENGTH", photonEnergy, absLYSO, nEntries);

  G4double scintEnergy[] = { 2.8*eV, 3.0*eV };
  G4double scintSpectrum[] = { 1.0, 1.0 };

  mptLYSO->AddProperty("SCINTILLATIONCOMPONENT1", scintEnergy, scintSpectrum, 2);
  mptLYSO->AddConstProperty("SCINTILLATIONYIELD", 3200./MeV);   // Fast ortam: %10
  mptLYSO->AddConstProperty("RESOLUTIONSCALE", 1.0);
  mptLYSO->AddConstProperty("SCINTILLATIONTIMECONSTANT1", 40.*ns);

  matLYSO->SetMaterialPropertiesTable(mptLYSO);

  // ==============================================================================
  // 2. TEKIL KRISTAL: 0.28 x 0.28 x 2.1 cm (G4Box YARI uzunluk alir)
  //    pitch 0.3 cm -> komsu kristaller arasinda 0.2 mm hava payi
  // ==============================================================================
  G4Box* solidLYSO = new G4Box("LYSO_Box", 0.14*cm, 0.14*cm, 1.05*cm);
  G4LogicalVolume* logicLYSO = new G4LogicalVolume(solidLYSO, matLYSO, "LYSO_LV");

  G4VisAttributes* visLYSO = new G4VisAttributes(G4Colour(0.0, 0.8, 1.0));
  visLYSO->SetVisibility(true);
  visLYSO->SetForceSolid(true);
  logicLYSO->SetVisAttributes(visLYSO);

  // ==============================================================================
  // 3. 8x8 KRISTAL MATRISI
  // ==============================================================================
  G4double pitch = 0.3 * cm;
  G4double offset = (8 - 1) * pitch / 2.0;
  G4double z_pos = 10.0 * cm;                 // kristal merkezi: 10 cm, arka yuz: 11.05 cm
  G4double crystal_backZ = z_pos + 1.05*cm;   // 11.05 cm

  std::vector<G4VPhysicalVolume*> pvLYSO;
  int copyNo = 0;
  for (int i = 0; i < 8; i++) {
      for (int j = 0; j < 8; j++) {
          G4double x_pos = i * pitch - offset;
          G4double y_pos = j * pitch - offset;

          pvLYSO.push_back(new G4PVPlacement(nullptr,
                            G4ThreeVector(x_pos, y_pos, z_pos),
                            logicLYSO,
                            "LYSO_Pixel",
                            logicWorld,
                            false,
                            copyNo,
                            checkOverlaps));
          copyNo++;
      }
  }

  // --- Reflektor: kristalden World'e (hava) gecen fotonlar geri yansitilir.
  //     Arka yuz isik kilavuzuna baktigi icin etkilenmez.
  auto reflSurf = new G4OpticalSurface("ReflSurf");
  reflSurf->SetType(dielectric_metal);
  reflSurf->SetFinish(polished);
  reflSurf->SetModel(unified);
  G4double reflR[] = { 0.98, 0.98 };
  auto mptRefl = new G4MaterialPropertiesTable();
  mptRefl->AddProperty("REFLECTIVITY", photonEnergy, reflR, nEntries);
  reflSurf->SetMaterialPropertiesTable(mptRefl);
  for (auto pv : pvLYSO) new G4LogicalBorderSurface("Refl", pv, physWorld, reflSurf);

  // ==============================================================================
  // 3b. ISIK KILAVUZU (isik paylasimini kontrol eden ana parametre: kalinlik)
  // ==============================================================================
  // Kalinlik (mm) varsayilan 1. Dosyayi degistirmeden secmek icin calistirirken:
  //   GUIDE_MM=0.5 ./exampleB1 makro.mac     (veya 1, 2)
  G4double guide_mm = 1.0;
  if (const char* env = std::getenv("GUIDE_MM")) guide_mm = std::atof(env);
  if (guide_mm <= 0) guide_mm = 1.0;
  G4double guide_halfZ = 0.5 * guide_mm * mm;
  G4cout << "### Isik kilavuzu kalinligi: " << guide_mm << " mm" << G4endl;
  G4Material* matGuide = nist->FindOrBuildMaterial("G4_PLEXIGLASS");
  auto mptGuide = new G4MaterialPropertiesTable();
  G4double rindexG[] = { 1.5, 1.5 };
  G4double absG[]    = { 10.*cm, 10.*cm };
  mptGuide->AddProperty("RINDEX", photonEnergy, rindexG, nEntries);
  mptGuide->AddProperty("ABSLENGTH", photonEnergy, absG, nEntries);
  matGuide->SetMaterialPropertiesTable(mptGuide);

  auto solidGuide = new G4Box("Guide_Box", 4*pitch, 4*pitch, guide_halfZ);
  auto logicGuide = new G4LogicalVolume(solidGuide, matGuide, "Guide_LV");
  new G4PVPlacement(nullptr, G4ThreeVector(0, 0, crystal_backZ + guide_halfZ),
                    logicGuide, "Guide", logicWorld, false, 0, checkOverlaps);

  // ==============================================================================
  // 4. SiPM MATRISI (8x8, 3 mm pitch)
  // ==============================================================================
  G4Material* matSi = nist->FindOrBuildMaterial("G4_Si");

  G4MaterialPropertiesTable* mptSi = new G4MaterialPropertiesTable();
  G4double rindexSi[] = { 3.42, 3.42 };
  G4double absSi[] = { 0.1*mm, 0.1*mm };
  mptSi->AddProperty("RINDEX", photonEnergy, rindexSi, 2);
  mptSi->AddProperty("ABSLENGTH", photonEnergy, absSi, 2);
  matSi->SetMaterialPropertiesTable(mptSi);

  G4double sipm_pitch = 0.3 * cm;
  G4double sipm_halfZ = 0.05 * cm;

  G4Box* solidSiPM = new G4Box("SiPM_Box", sipm_pitch/2.0, sipm_pitch/2.0, sipm_halfZ);
  G4LogicalVolume* logicSiPM = new G4LogicalVolume(solidSiPM, matSi, "SiPM_LV");

  G4VisAttributes* visSiPM = new G4VisAttributes(G4Colour(0.2, 1.0, 0.2));
  visSiPM->SetVisibility(true);
  visSiPM->SetForceSolid(true);
  logicSiPM->SetVisAttributes(visSiPM);

  // SiPM, kilavuzun hemen arkasinda: 11.05 + 0.1 + 0.05 = 11.2 cm
  G4double sipm_z_pos = crystal_backZ + 2*guide_halfZ + sipm_halfZ;
  G4double offset_sipm = (8 - 1) * sipm_pitch / 2.0;

  int copyNoSiPM = 0;
  for (int i = 0; i < 8; i++) {
      for (int j = 0; j < 8; j++) {
          G4double x_pos = i * sipm_pitch - offset_sipm;
          G4double y_pos = j * sipm_pitch - offset_sipm;

          new G4PVPlacement(nullptr,
                            G4ThreeVector(x_pos, y_pos, sipm_z_pos),
                            logicSiPM,
                            "SiPM_Pixel",
                            logicWorld,
                            false,
                            copyNoSiPM,
                            checkOverlaps);
          copyNoSiPM++;
      }
  }

  fScoringVolume = logicSiPM;

  return physWorld;
}

void DetectorConstruction::ConstructSDandField()
{
    G4SDManager* sdManager = G4SDManager::GetSDMpointer();
    G4MultiFunctionalDetector* pixelDet = new G4MultiFunctionalDetector("PixelDet");
    sdManager->AddNewDetector(pixelDet);

    G4VPrimitiveScorer* edepScorer = new G4PSEnergyDeposit("Edep");

    // OPSIYONEL: SiPM'e dogrudan gama/elektron kaynakli Edep'i dislamak icin
    // asagidaki satirin basindaki // isaretini kaldir. Edep sifira duserse geri koy.
    // edepScorer->SetFilter(new G4SDParticleFilter("optFilter", "opticalphoton"));

    pixelDet->RegisterPrimitive(edepScorer);

    SetSensitiveDetector("SiPM_LV", pixelDet);
}
}
