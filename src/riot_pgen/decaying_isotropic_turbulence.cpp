//========================================================================================
//  LAST CHECKED/MODIFIED: Jeremie Janin ( jjanin@lanl.gov ), day 09/10/2026
//
//  DESCRIPTION: Calculation of synthetic flucluating velocities using 
//               Random Fourier Modes (RFM)
//             
//               u_i(x_j, t) = 2 * sum_i[u^n * cos(k_j^n . x_j + Psi^n )] Sigma_i^n
//
//               with :   
//                    -  u^n     : amplitude of the n-th Fourier mode   
//                    -  k_j^n   : wave vector of the n-th Fourier mode   
//                    -  x_j     : coordinates   
//                    -  Psi^n   : phase of the n-th Fourier mode   
//                
//               The amplitude u_n of each Fourier mode is given by:
//                
//                         u_n = sqrt( E(k^n) dk^n ) 
//             
//               with E a prescribed energy spectrum: Passot Pouquet and von Karman Pao 
//
//               Reference: 
//                  "Stochastic approach to noise modelling for free turbulent flows"
//                  W. Bechara, C. Bailli, P. Lafon, S.M. Candel 
//                  AIAA Journal, vol 32, n3, 1994
//========================================================================================

#include <cmath>
#include <random>
#include <string>
#include <vector>

#include "riot_pgen/pgen.hpp"
#include <globals.hpp>
#include <singularity-eos/eos/eos.hpp>

namespace dit {
using parthenon::ParArray1D;
using namespace RiotEOS;

//----------------------------------------------------------------------------------------
// Static, mode-level data — generated once, shared by every MeshBlock/rank.
//----------------------------------------------------------------------------------------
namespace {
bool modes_ready = false;
int nb_modes = 0;

ParArray1D<Real> d_kappa_x, d_kappa_y, d_kappa_z; // unit wave-vector directions
ParArray1D<Real> d_sigma_x, d_sigma_y, d_sigma_z; // unit polarization directions
ParArray1D<Real> d_psi;                            // random phases
ParArray1D<Real> d_kn;                              // wave numbers |k_n|
ParArray1D<Real> d_un;                              // mode amplitudes sqrt(E(k)*dk)

Real kappa_cut_g = 0.0;
} // namespace

//----------------------------------------------------------------------------------------
//! \brief von Karman-Pao / Passot-Pouquet energy spectrum E(kappa)
Real EnergySpectrum(Real kappa, Real kt, Real Lt, Real kappa_kol,
                     const std::string &spectrum, Real alpha_e, Real alpha_l) {
  const Real kappa_e = 1.0 / alpha_l / Lt;
  Real result = 0.0;
  if (spectrum == "Passot_Pouquet") {
    const Real xx = alpha_e * kt;
    const Real yy = (kappa / kappa_e) * (kappa / kappa_e);
    result = (xx / kappa_e) * yy * yy * std::exp(-2.0 * yy);
  } else { // von_Karman_Pao (default)
    const Real xx = alpha_e * kt / 1.5;
    const Real yy = (kappa * kappa) / (kappa_e * kappa_e);
    result = (xx / kappa_e) * yy * yy / std::pow(1.0 + yy, 17.0 / 6.0);
    result *= std::exp(-2.0 * std::pow(kappa / kappa_kol, 2.0));
  }
  return result;
}

//----------------------------------------------------------------------------------------
//! \brief wave number of mode n (log or linear discretization)
Real WaveNumberN(int n, int N, const std::string &disc, Real kmin, Real kmax) {
  if (n == 1) return kmin;
  Real result = kmin;
  if (disc == "linear") {
    const Real dk = (kmax - kmin) / static_cast<Real>(N);
    result += static_cast<Real>(n) * dk;
  } else { // logarithmic
    result *= std::pow(kmax / kmin, static_cast<Real>(n) / static_cast<Real>(N));
  }
  return result;
}

Real CutOffWaveNumber(Real dx, Real C_G) { return 2.0 * M_PI / C_G / dx; }

//----------------------------------------------------------------------------------------
//! \brief Compute the RFM modes once, identically on every rank (fixed seed => no bcast
//!        needed). Mirrors module_synthetic_velocity.f90.
void ComputeModes(ParameterInput *pin, Real dx) {
  nb_modes = pin->GetOrAddInteger("dit", "nb_modes", 2000);
  const int seed = pin->GetOrAddInteger("dit", "seed", 42);
  const Real kt = pin->GetOrAddReal("dit", "kt", 1.3375e9);
  const Real Lt = pin->GetOrAddReal("dit", "Lt", 2.4);
  const Real nu_l = pin->GetOrAddReal("dit", "nu_l", 0.15);
  const Real C_G = pin->GetOrAddReal("dit", "C_G", 2.0);
  const Real alpha_l = pin->GetOrAddReal("dit", "alpha_l", 1.33899);
  const Real alpha_e = pin->GetOrAddReal("dit", "alpha_e", 1.45276);
  const Real alpha_rfm = pin->GetOrAddReal("dit", "alpha_rfm", 0.01);
  const std::string spectrum = pin->GetOrAddString("dit", "spectrum", "von_Karman_Pao");
  const std::string fourier_disc =
      pin->GetOrAddString("dit", "fourier_disc", "logarithmic");

  const Real urms = std::sqrt(kt / 1.5);
  const Real epsilon = urms * urms * urms / Lt;
  const Real kappa_kol = std::pow(epsilon / (nu_l * nu_l * nu_l), 0.25);

  const Real kappa_e = 1.0 / alpha_l / Lt;
  const Real kappa_min = alpha_rfm * kappa_e;
  const Real kappa_max = CutOffWaveNumber(dx, C_G);
  kappa_cut_g = kappa_max;

  std::vector<Real> h_psi(nb_modes), h_kx(nb_modes), h_ky(nb_modes), h_kz(nb_modes),
      h_sx(nb_modes), h_sy(nb_modes), h_sz(nb_modes), h_kn(nb_modes), h_un(nb_modes);

  std::mt19937_64 gen(seed); // fixed seed => identical on every MPI rank
  std::uniform_real_distribution<Real> uni(0.0, 1.0);

  for (int n = 1; n <= nb_modes; ++n) {
    const Real rpsi = uni(gen);
    const Real rphi = uni(gen);
    const Real rtheta = uni(gen);
    const Real ralpha = uni(gen);

    const Real psi_n = 2.0 * M_PI * rpsi;
    const Real cos_phi = std::cos(M_PI * rphi);
    const Real sin_phi = std::sqrt(1.0 - cos_phi * cos_phi);
    const Real cos_theta = 1.0 - 2.0 * rtheta;
    const Real sin_theta = std::sqrt(1.0 - cos_theta * cos_theta);
    const Real cos_alpha = std::cos(2.0 * M_PI * ralpha);
    const Real sin_alpha = std::sqrt(1.0 - cos_alpha * cos_alpha);

    const Real kx = sin_theta * cos_phi;
    const Real ky = sin_theta * sin_phi;
    const Real kz = cos_theta;

    const Real sx = cos_phi * cos_theta * cos_alpha - sin_phi * sin_alpha;
    const Real sy = sin_phi * cos_theta * cos_alpha + cos_phi * sin_alpha;
    const Real sz = -sin_theta * cos_alpha;

    const int idx = n - 1;
    h_psi[idx] = psi_n;
    h_kx[idx] = kx;
    h_ky[idx] = ky;
    h_kz[idx] = kz;
    h_sx[idx] = sx;
    h_sy[idx] = sy;
    h_sz[idx] = sz;

    const Real kn = WaveNumberN(n, nb_modes, fourier_disc, kappa_min, kappa_max);
    const Real knp = WaveNumberN(n + 1, nb_modes, fourier_disc, kappa_min, kappa_max);
    const Real En =
        EnergySpectrum(kn, kt, Lt, kappa_kol, spectrum, alpha_e, alpha_l);

    h_kn[idx] = kn;
    h_un[idx] = std::sqrt(std::max(En * (knp - kn), 0.0));
  }

  // Allocate device views and copy.
  d_kappa_x = ParArray1D<Real>("dit_kappa_x", nb_modes);
  d_kappa_y = ParArray1D<Real>("dit_kappa_y", nb_modes);
  d_kappa_z = ParArray1D<Real>("dit_kappa_z", nb_modes);
  d_sigma_x = ParArray1D<Real>("dit_sigma_x", nb_modes);
  d_sigma_y = ParArray1D<Real>("dit_sigma_y", nb_modes);
  d_sigma_z = ParArray1D<Real>("dit_sigma_z", nb_modes);
  d_psi = ParArray1D<Real>("dit_psi", nb_modes);
  d_kn = ParArray1D<Real>("dit_kn", nb_modes);
  d_un = ParArray1D<Real>("dit_un", nb_modes);

  auto copy_in = [](ParArray1D<Real> &dev, std::vector<Real> &host) {
    auto h = Kokkos::create_mirror_view(dev);
    for (size_t i = 0; i < host.size(); ++i) h(i) = host[i];
    Kokkos::deep_copy(dev, h);
  };
  copy_in(d_kappa_x, h_kx);
  copy_in(d_kappa_y, h_ky);
  copy_in(d_kappa_z, h_kz);
  copy_in(d_sigma_x, h_sx);
  copy_in(d_sigma_y, h_sy);
  copy_in(d_sigma_z, h_sz);
  copy_in(d_psi, h_psi);
  copy_in(d_kn, h_kn);
  copy_in(d_un, h_un);
  
if (parthenon::Globals::my_rank == 0) {
  printf("Rank 0: kappa_x[0]=%.16e, psi[0]=%.16e\n", h_kx[0], h_psi[0]);
}
if (parthenon::Globals::my_rank == 1) {
  printf("Rank 1: kappa_x[0]=%.16e, psi[0]=%.16e\n", h_kx[0], h_psi[0]);
}
  modes_ready = true;
}

//----------------------------------------------------------------------------------------
//! \fn void dit::ProblemGenerator
//! \brief Initialize dit: uniform rho0, P0, and RFM-based fluctuating velocity field.
void ProblemGenerator(MeshBlock *pmb, ParameterInput *pin) {
  using parthenon::MakePackDescriptor;
  namespace ccbulk = cell_variables::cell_averaged::bulk;
  namespace ccmat = cell_variables::cell_averaged::mat;
  auto &rc = pmb->meshblock_data.Get();

  for (auto &var : rc->GetVariableVector()) {
    if (!var->IsAllocated()) pmb->AllocateSparse(var->label());
  }

  // Check if ionization is enabled
  const bool do_ionization = pin->GetOrAddBoolean("physics", "ionization", false);

  const Real rho0 = pin->GetOrAddReal("dit", "rho0", 1.178e-3);
  const Real P0 = pin->GetOrAddReal("dit", "P0", 1.0e6);

  IndexRange ib = pmb->cellbounds.GetBoundsI(IndexDomain::entire);
  IndexRange jb = pmb->cellbounds.GetBoundsJ(IndexDomain::entire);
  IndexRange kb = pmb->cellbounds.GetBoundsK(IndexDomain::entire);

  auto eos_vec = pmb->packages.Get("materials")->Param<ParArray1D<EOS>>("d.d.EOS");
  
  auto &coords = pmb->coords;
  const Mesh *pmesh = pmb->pmy_mesh;
  const parthenon::RegionSize &mesh_size = pmesh->mesh_size;
  const int nx1_mesh = pmesh->mesh_size.nx(X1DIR);
  const Real dx1_mesh = (mesh_size.xmax(X1DIR) - mesh_size.xmin(X1DIR)) / nx1_mesh;

  // Generate the RFM modes exactly once for the whole run (grid-cell size sets kappa_max)
  if (!modes_ready) {
    ComputeModes(pin, dx1_mesh);
  }

  const int N = nb_modes;
  const Real kappa_cut = kappa_cut_g;
  auto kappa_x = d_kappa_x, kappa_y = d_kappa_y, kappa_z = d_kappa_z;
  auto sigma_x = d_sigma_x, sigma_y = d_sigma_y, sigma_z = d_sigma_z;
  auto psi = d_psi, kn_arr = d_kn, un_arr = d_un;

  // Separate code paths based on ionization
  if (do_ionization) {
    auto materials_pkg = pmb->packages.Get("materials");
    auto electron_eos_vec = materials_pkg->Param<ParArray1D<EOS>>("d.d.electron_EOS");
    
    static auto desc =
        MakePackDescriptor<ccmat::rho, ccmat::internal_energy, ccmat::volume_fraction,
                           ccbulk::total_material_energy, ccbulk::momentum,
                           ccbulk::electron_temperature, ccbulk::electron_internal_energy>(
            (pmb->resolved_packages).get());
    auto v = desc.GetPack(rc.get());

    const int nummat =
        v.GetUpperBoundHost(0, ccmat::rho()) - v.GetLowerBoundHost(0, ccmat::rho()) + 1;
    PARTHENON_REQUIRE(nummat == 1, "dit is only for one mat");

    pmb->par_for(
        "ProblemGenerator::dit", kb.s, kb.e, jb.s, jb.e, ib.s, ib.e,
        KOKKOS_LAMBDA(const int k, const int j, const int i) {
          v(0, ccmat::volume_fraction(), k, j, i) = 1.0;

          const Real x = coords.Xc<parthenon::X1DIR>(i);
          const Real y = coords.Xc<parthenon::X2DIR>(j);
          const Real z = coords.Xc<parthenon::X3DIR>(k);

          Real vx = 0.0, vy = 0.0, vz = 0.0;
          for (int n = 0; n < N; ++n) {
            const Real kn = kn_arr(n);
            if (kn <= kappa_cut) {
              const Real arg = psi(n) + kn * (kappa_x(n) * x + kappa_y(n) * y +
                                               kappa_z(n) * z);
              const Real yy = 2.0 * un_arr(n) * std::cos(arg);
              vx += yy * sigma_x(n);
              vy += yy * sigma_y(n);
              vz += yy * sigma_z(n);
            }
          }

          v(0, ccmat::rho(), k, j, i) = rho0;
          const Real u = energy_from_rho_P(eos_vec(0), rho0, P0);
          v(0, ccmat::internal_energy(), k, j, i) = u;

          v(0, ccbulk::momentum(0), k, j, i) = rho0 * vx;
          v(0, ccbulk::momentum(1), k, j, i) = rho0 * vy;
          v(0, ccbulk::momentum(2), k, j, i) = rho0 * vz;

          const Real ekin = 0.5 * rho0 * (vx * vx + vy * vy + vz * vz);
          v(0, ccbulk::total_material_energy(), k, j, i) = u + ekin;

          // Initialize electron fields
          const Real znuc = eos_vec(0).MeanAtomicNumber();
          const Real esplit = znuc / (1.0 + znuc);  // electron fraction
          
          // Compute temperature from total internal energy
          const Real Cv = eos_vec(0).SpecificHeatFromDensityInternalEnergy(rho0, u/rho0);
          const Real T = u / (rho0 * Cv);
          
          // For fully ionized, Te = Ti (thermal equilibrium)
          v(0, ccbulk::electron_temperature(), k, j, i) = T;
          
          // Split internal energy between electrons and ions
          const Real ue = esplit * u;
          v(0, ccbulk::electron_internal_energy(), k, j, i) = ue;
        });
  } else {
    // No ionization case
    static auto desc =
        MakePackDescriptor<ccmat::rho, ccmat::internal_energy, ccmat::volume_fraction,
                           ccbulk::total_material_energy, ccbulk::momentum>(
            (pmb->resolved_packages).get());
    auto v = desc.GetPack(rc.get());

    const int nummat =
        v.GetUpperBoundHost(0, ccmat::rho()) - v.GetLowerBoundHost(0, ccmat::rho()) + 1;
    PARTHENON_REQUIRE(nummat == 1, "dit is only for one mat");

    pmb->par_for(
        "ProblemGenerator::dit", kb.s, kb.e, jb.s, jb.e, ib.s, ib.e,
        KOKKOS_LAMBDA(const int k, const int j, const int i) {
          v(0, ccmat::volume_fraction(), k, j, i) = 1.0;

          const Real x = coords.Xc<parthenon::X1DIR>(i);
          const Real y = coords.Xc<parthenon::X2DIR>(j);
          const Real z = coords.Xc<parthenon::X3DIR>(k);

          Real vx = 0.0, vy = 0.0, vz = 0.0;
          for (int n = 0; n < N; ++n) {
            const Real kn = kn_arr(n);
            if (kn <= kappa_cut) {
              const Real arg = psi(n) + kn * (kappa_x(n) * x + kappa_y(n) * y +
                                               kappa_z(n) * z);
              const Real yy = 2.0 * un_arr(n) * std::cos(arg);
              vx += yy * sigma_x(n);
              vy += yy * sigma_y(n);
              vz += yy * sigma_z(n);
            }
          }

          v(0, ccmat::rho(), k, j, i) = rho0;
          const Real u = energy_from_rho_P(eos_vec(0), rho0, P0);
          v(0, ccmat::internal_energy(), k, j, i) = u;

          v(0, ccbulk::momentum(0), k, j, i) = rho0 * vx;
          v(0, ccbulk::momentum(1), k, j, i) = rho0 * vy;
          v(0, ccbulk::momentum(2), k, j, i) = rho0 * vz;

          const Real ekin = 0.5 * rho0 * (vx * vx + vy * vy + vz * vz);
          v(0, ccbulk::total_material_energy(), k, j, i) = u + ekin;
        });
  }
  
  return;
}

} // namespace dit