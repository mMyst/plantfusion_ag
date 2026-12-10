import concurrent.futures
import itertools
import os
from simulations.full_coupling.WheatLuz_LUBBAC_emergence import simulation as simulation_std
from simulations.full_coupling.WheatLuz_LUBBAC_emergence_autoreg import simulation as simulation_autoreg
from postprocessing.wheat_postpro import w_postpro

# Define the range of values to test
ids_usm = [1, 2, 21, 22]
GAIc = [0.11, 0.2]
autoreg = [1]

in_folder_legume = 'inputs_soil_legume'
in_folder_wheat = "inputs_fspmwheat"
start_wheat = '18/11/2024'
simulation_length = 3430
write_geo = True
usmfolder = 'LUBBAC'


def run_simulation(usm, gaic, auto):
    try:
        # Sélection de la fonction selon autoreg
        simulation = simulation_autoreg if auto == 1 else simulation_std

        # Séparer les dossiers de sortie pour éviter les écrasements en parallèle
        sim_out_folder = f"C:/Users/agrumel/Documents/Data/Sorties GxGxM/{usm}_GAIc{gaic}_autoreg{auto}"
        print(f"Running simulation (usm={usm}, GAIc={gaic}, autoreg={auto}) -> {sim_out_folder}")

        simulation(
            in_folder_legume,
            in_folder_wheat,
            out_folder=sim_out_folder,
            id_usm=usm,
            GAIc=gaic,
            wheatroot_type="profile",
            min_depth=0.01,  # m
            start_wheat=start_wheat,
            simulation_length=simulation_length,
            writegeo=write_geo,
            geostep=10,
            run_postprocessing=True,
            run_graphs=True,
            usm_folder=usmfolder
        )
        print(f"Simulation (usm={usm}, GAIc={gaic}, autoreg={auto}) completed successfully.")
    except Exception as e:
        print(f"Error running simulation (usm={usm}, GAIc={gaic}, autoreg={auto}): {e}")


def run_postprocessings(usm):
    try:
        out_folder = "C:\\Users\\agrumel\\Documents\\Data\\Sorties GxGxM_2\\"
        print(f"Running postprocessing for {usm} with output folder: {out_folder}")

        w_postpro(
            out_folder=out_folder,
            run_postprocessing=True,
            run_graphs=True
        )
        print(f"Postprocessing for {usm} completed successfully.")
    except Exception as e:
        print(f"Error running postprocessing for {usm}: {e}")


if __name__ == '__main__':
    # Générer toutes les combinaisons en filtrant autoreg == 1 sur les usm 2 et 22
    combinations = [
        (usm, gaic, auto)
        for usm, gaic, auto in itertools.product(ids_usm, GAIc, autoreg)
        if auto == 0 or usm in [1, 21]
    ]

    print(f"{len(combinations)} simulations à lancer :")
    for usm, gaic, auto in combinations:
        print(f"  - usm={usm}, GAIc={gaic}, autoreg={auto}")

    num_cores = os.cpu_count()
    num_workers = max(1, num_cores - 3)
    print(f"Using {num_workers} workers out of {num_cores} available cores.")

    with concurrent.futures.ProcessPoolExecutor(max_workers=num_workers) as executor:
        futures = [
            executor.submit(run_simulation, usm, gaic, auto)
            for usm, gaic, auto in combinations
        ]
        concurrent.futures.wait(futures)