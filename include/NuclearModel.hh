#ifndef NuclearModel_h
#define NuclearModel_h 1

#include "globals.hh"
#include "G4ThreeVector.hh"

class NuclearModel
{
public:
    static G4double LocalDensity(G4double r_fm);
    static G4double LocalFermiMomentum(G4double r_fm);

    static G4double SampleNuclearRadius();
    static G4ThreeVector SampleNucleonMomentum();
    static G4ThreeVector SampleNucleonMomentum(G4double r_fm);

    static G4double SampleBindingEnergy(G4double r_fm);

    static G4double NucleonRemovalEnergy(G4int pdg);

    static constexpr G4double kAr40_R    = 3.530;
    static constexpr G4double kAr40_a    = 0.520;
    static constexpr G4double kAr40_rho0 = 0.160;

    static constexpr G4double kEbAvg_Ar40 = 28.5e-3;

    static constexpr G4double kHbarC_GeV_fm = 0.197327;

    static constexpr G4double kRmaxSampling_fm = 7.0;
};

#endif
