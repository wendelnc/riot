#!/usr/bin/env python3
import riot


def make_input():

    riot.input("riot", problem="dit")

    riot.input("parthenon/job", problem_id="dit")

    riot.input("parthenon/output0", file_type="rst", dt=0.05)

    riot.input(
        "parthenon/output1",
        variables=[
            "c.c.bulk.rho",           # rho
            "c.c.bulk.pres",          # prs
            "c.c.bulk.velocity",      # xdt, ydt, zdt
            "c.c.bulk.temperature",   # ten
            "c.c.bulk.ske",           # ske
        ],
        file_type="hdf5",
        dt=0.01,  
    )

    riot.input("parthenon/output2", file_type="hst", dt=0.01, packages="hydro")

    riot.input(
        "parthenon/time",
        nlim=-1,
        tlim=1.3,
        integrator="rk2",
        ncycle_out=2,
    )

    # Domain: imxset * dxset = 128 * 0.4090615434362 = 52.3598775598299
    riot.input(
        "parthenon/mesh",
        nghost=4,
        nx1=64, x1min=0.0, x1max=52.3598775598299, 
        ix1_bc="periodic", ox1_bc="periodic",
        nx2=64, x2min=0.0, x2max=52.3598775598299,
        ix2_bc="periodic", ox2_bc="periodic",
        nx3=64, x3min=0.0, x3max=52.3598775598299,
        ix3_bc="periodic", ox3_bc="periodic",
    )

    riot.input(
        "parthenon/meshblock",
        nx1=16,
        nx2=16,
        nx3=16,
    )

    riot.input("materials", sparse_dealloc=False)

# Material 0 (AIR)
    riot.input(
        "material0",
        name="air",
        eos="air_eos",
        electron_eos="air_eos",  # Required for ionization
    )

    riot.input(
        "air_eos",
        eos_type="IdealGas",
        Gamma=1.4,
        Cv=7.151247221e6,
        zsplit=True,             # Required for ionization
        mean_atomic_mass=29.0,   # Approximate for air
        mean_atomic_number=14.5, # Approximate for air
    )

    riot.input(
        "physics",
        hydro=True,
    )

    # Hydro settings (converted from Hydro section)
    riot.input(
        "hydro",
        recon="plm",         # unsplit_order = "linear"
        riemann="hllc",         # unsplit_riemann = "hllc"
        cfl=0.9,
        amr_interface=True,
    )

    riot.input(
        "dit",
        rho0=1.178e-3,
        P0=1.0e6,
        nb_modes=2000,
        seed=42,
        kt=739.26,
        Lt=2.4,
        nu_l=0.15,
        C_G=2.0,
        alpha_l=1.33899,
        alpha_e=1.45276,
        alpha_rfm=0.01,
        spectrum="von_Karman_Pao",
        fourier_disc="logarithmic",
    )
  
if __name__ == "__main__":
    make_input()
    riot.input.generate_input()