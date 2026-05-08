#include "NuclearModel.hh"
#include "G4SystemOfUnits.hh"
#include "G4RandomDirection.hh"
#include "Randomize.hh"
#include <cmath>

G4double NuclearModel::LocalDensity(G4double r_fm)
{
    return kAr40_rho0 / (1.0 + std::exp((r_fm - kAr40_R) / kAr40_a));
}

G4double NuclearModel::LocalFermiMomentum(G4double r_fm)
{
    const G4double rho = LocalDensity(r_fm);
    if (rho <= 0.0) return 0.0;
    const G4double kF_inv_fm = std::cbrt(1.5 * M_PI * M_PI * rho);
    return kF_inv_fm * kHbarC_GeV_fm * GeV;
}

G4double NuclearModel::SampleNuclearRadius()
{
    const G4double maxWeight = kAr40_rho0 * kAr40_R * kAr40_R;

    for (G4int attempt = 0; attempt < 1000; ++attempt) {
        const G4double r = kRmaxSampling_fm * G4UniformRand();
        const G4double rho = LocalDensity(r);
        const G4double weight = rho * r * r;
        if (G4UniformRand() * maxWeight * 1.5 < weight) return r;
    }
    return kAr40_R * 0.6;
}

G4ThreeVector NuclearModel::SampleNucleonMomentum()
{
    const G4double r = SampleNuclearRadius();
    return SampleNucleonMomentum(r);
}

G4ThreeVector NuclearModel::SampleNucleonMomentum(G4double r_fm)
{
    const G4double kF = LocalFermiMomentum(r_fm);
    if (kF <= 0.0) return G4ThreeVector(0, 0, 0);
    const G4double pmag = kF * std::cbrt(G4UniformRand());
    return G4RandomDirection() * pmag;
}

G4double NuclearModel::SampleBindingEnergy(G4double r_fm)
{
    const G4double rho = LocalDensity(r_fm);
    const G4double rhoNorm = rho / kAr40_rho0;

    const G4double Eb_central = 35.0 * MeV;
    const G4double Eb_surface = 12.0 * MeV;

    const G4double Eb_mean = Eb_surface + (Eb_central - Eb_surface) * rhoNorm;

    const G4double Eb = Eb_mean + 6.0 * MeV * (G4UniformRand() - 0.5);
    return std::max(8.0 * MeV, Eb);
}

G4double NuclearModel::NucleonRemovalEnergy(G4int pdg)
{
    if (pdg == 2212) return 21.0 * MeV;
    if (pdg == 2112) return 28.0 * MeV;
    return 27.0 * MeV;
}
