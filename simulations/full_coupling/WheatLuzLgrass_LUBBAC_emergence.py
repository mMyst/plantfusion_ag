from plantfusion.adel_wheat_wrapper import Wheat_wrapper
from plantfusion.l_egume_wrapper import L_egume_wrapper
from plantfusion.l_grass_wrapper import L_grass_wrapper
from plantfusion.light_wrapper import Light_wrapper
from plantfusion.soil_wrapper import Soil_wrapper
from plantfusion.indexer import Indexer
from plantfusion.planter import Planter, grid_pattern
from elongwheat import tillering as elongwheat_tillering

import numpy as np
import time
import datetime
import os
import math


def simulation(
    in_folder_legume,
    in_folder_wheat,
    out_folder,
    start_wheat,
    simulation_length,
    id_usm,
    in_folder_lgrass="",
    start_lgrass=None,
    usm_folder="LUBBAC",
    run_postprocessing=False,
    run_graphs=False,
    writegeo=False,
    geostep=1,
    wheatroot_type="profile",
    lgrassroot_type="profile",
    min_depth=None,
    GAIc=0.07,
):
    os.makedirs(os.path.normpath(out_folder), exist_ok=True)

    ######################
    ### INITIALIZATION ###
    ######################

    legume_name = "legume"
    lgrass_name = "lgrass"
    wheat_name = "wheat"

    if start_lgrass is None:
        start_lgrass = start_wheat

    # Ordering [legume, lgrass, wheat] preserves contiguous plant slices across pre-emergence phases
    indexer = Indexer(
        global_order=[legume_name, lgrass_name, wheat_name],
        wheat_names=[wheat_name],
        legume_names=[legume_name],
        lgrass_names=[lgrass_name],
    )

    tillers_replications = {"T1": 0.5, "T2": 0.5, "T3": 0.5, "T4": 0.5, "T5": 0.5}
    sky = "turtle46"
    RERmax_vegetative_stages_example = None

    senescwheat_timestep = 1
    light_timestep = 4

    # Spatial grid pattern: Alfalfa | L-Grass | Wheat | Wheat | L-Grass | Alfalfa
    col_pattern = (legume_name, lgrass_name, wheat_name, wheat_name, lgrass_name, legume_name)
    n_rows = 6
    n_cols = 6
    cell_size = 0.05  # m

    domain, full_grid = grid_pattern(
        n_cols=n_cols,
        n_rows=n_rows,
        cell_size=cell_size,
        col_pattern=col_pattern,
        noise=None,
    )

    planter = Planter(
        indexer=indexer,
        generation_type="forced",
        save_wheat_positions=True,
        positions_grid=full_grid,
        domain=domain,
    )

    legume = L_egume_wrapper(
        name=legume_name,
        indexer=indexer,
        in_folder=in_folder_legume,
        out_folder=out_folder,
        nameconfigfile="liste_usms_couplage.xls",
        ongletconfigfile=usm_folder,
        IDusm=id_usm,
        planter=planter,
        caribu_scene=True,
    )

    lgrass = L_grass_wrapper(
        name=lgrass_name,
        indexer=indexer,
        in_folder=in_folder_lgrass if in_folder_lgrass else in_folder_wheat,
        out_folder=out_folder,
        planter=planter,
        caribu_scene=True,
        external_soil_model=True,
        METEO_FILENAME=os.path.join(in_folder_wheat, "LUBBAC_H_24_25_capteurs.csv"),
        sowing_date=start_lgrass,
        site="LUBBAC",
        SOIL_PARAMETERS_FILENAME="inputs_soil_legume/Parametres_plante_exemple.xls",
        SOIL_PARAMETERS_SHEETNAME="RGA",
        genotype_sheet="FC",
        option_tallage=True,
        option_senescence=True,
        option_floraison=True,
        option_morphogenetic_regulation_by_carbon=False,
        rootdistribtype=lgrassroot_type,
    )

    wheat = Wheat_wrapper(
        name=wheat_name,
        in_folder=in_folder_wheat,
        out_folder=out_folder,
        planter=planter,
        indexer=indexer,
        external_soil_model=True,
        nitrates_uptake_forced=False,
        tillers_replications=tillers_replications,
        update_parameters_all_models=RERmax_vegetative_stages_example,
        METEO_FILENAME="LUBBAC_H_24_25_capteurs.csv",
        SENESCWHEAT_TIMESTEP=senescwheat_timestep,
        LIGHT_TIMESTEP=light_timestep,
        SOIL_PARAMETERS_FILENAME="inputs_soil_legume/Parametres_plante_exemple.xls",
        AXES_INITIAL_STATE_FILENAME="axes_initial_state.csv",
        HIDDENZONES_INITIAL_STATE_FILENAME="hiddenzones_initial_state.csv",
        MANAGEMENT_FILENAME="management.csv",
        rootdistribtype=wheatroot_type,
        gaic=GAIc,
    )

    lighting = Light_wrapper(
        lightmodel="caribu",
        out_folder=out_folder,
        sky=sky,
        planter=planter,
        indexer=indexer,
        legume_wrapper=legume,
        writegeo=writegeo,
        geostep=geostep,
    )

    soil = Soil_wrapper(
        in_folder=in_folder_legume,
        out_folder=out_folder,
        IDusm=id_usm,
        nameconfigfile="liste_usms_couplage.xls",
        ongletconfigfile=usm_folder,
        legume_wrapper=legume,
        planter=planter,
        opt_residu=0,
        save_results=True,
    )

    histo_restrans_caribu = []

    ##################
    ### SIMULATION ###
    ##################
    try:
        current_time_of_the_system = time.time()
        t_legume = 0

        wheat.start_time = wheat.meteo[wheat.meteo["Date"] == start_wheat].index[0]
        lgrass_start_idx = wheat.meteo[wheat.meteo["Date"] == start_lgrass].index[0]

        doy_lgrass_start = int(lgrass.doy(lgrass_start_idx, soil3ds=True))
        doy_wheat_start = int(lgrass.doy(wheat.start_time, soil3ds=True))
        legume_doy_deb = int(legume.lsystem.DOYdeb)

        nb_iter_legume_only = max(0, doy_lgrass_start - legume_doy_deb)
        nb_iter_legume_lgrass = max(0, doy_wheat_start - max(doy_lgrass_start, legume_doy_deb))

        # --- Phase 1: L-egume alone (before L-Grass and Wheat emergence) ---
        for t in range(nb_iter_legume_only):
            legume.derive(t_legume)

            lighting.writegeo = (t % geostep == 0) if writegeo else False
            scene_legume = legume.light_inputs(elements="triangles")
            lighting.run(scenes=[scene_legume], day=legume.doy(), parunit="RG")
            legume.light_results(legume.energy(), lighting)

            (
                N_content_roots_per_plant,
                roots_length_per_plant_per_soil_layer,
                plants_soil_parameters,
                plants_light_interception,
            ) = legume.soil_inputs()
            soil.run(
                legume.doy(),
                [N_content_roots_per_plant],
                [roots_length_per_plant_per_soil_layer],
                [plants_soil_parameters],
                [plants_light_interception],
            )
            legume.soil_results(soil.results, planter)

            histo_restrans_caribu.append(legume.res_trans.copy())
            legume.run()
            t_legume += 1

        # --- Phase 2: L-egume + L-Grass daily coupling (if L-Grass emerges before Wheat) ---
        for t in range(nb_iter_legume_lgrass):
            legume.derive(t_legume)

            lighting.writegeo = (t_legume % geostep == 0) if writegeo else False
            scene_legume = legume.light_inputs(elements="triangles")
            scene_lgrass = lgrass.light_inputs(planter)
            lighting.run(scenes=[scene_legume, scene_lgrass], day=legume.doy(), parunit="RG")

            legume.light_results(legume.energy(), lighting)
            lgrass.light_results(lgrass.energy(), lighting, daily=True)

            n_leg, r_leg, p_leg, e_leg = legume.soil_inputs()
            n_lgr, r_lgr, p_lgr, e_lgr = lgrass.soil_inputs(soil, planter, lighting)
            soil.run(
                legume.doy(),
                [n_leg, n_lgr],
                [r_leg, r_lgr],
                [p_leg, p_lgr],
                [e_leg, e_lgr],
            )
            legume.soil_results(soil.results, planter)
            lgrass.soil_results(soil.results, planter)

            histo_restrans_caribu.append(legume.res_trans.copy())
            legume.run()
            lgrass.run_day()
            t_legume += 1

        # --- Phase 3: Full hourly coupling (L-egume + L-Grass + Wheat) ---
        wheat_t_count = 0
        wheat_day_count = 0
        light_run_count = 0

        for t_wheat in range(wheat.start_time, wheat.start_time + simulation_length, wheat.SENESCWHEAT_TIMESTEP):
            wheat_t_count += 1
            print(f"cn_wheat / lgrass timestep : {wheat_t_count}/{simulation_length}")

            activate_daily = wheat.doy(t_wheat) != wheat.next_day_next_hour(t_wheat)
            daylight = (t_wheat % light_timestep == 0) and (wheat.PARi_next_hours(t_wheat) > 0)

            if daylight or activate_daily:
                if activate_daily:
                    legume.derive(t_legume)

                lighting.writegeo = (light_run_count % geostep == 0) if writegeo else False

                wheat_input, stems = wheat.light_inputs(planter)
                legume_input = legume.light_inputs(elements="triangles")
                lgrass_input = lgrass.light_inputs(planter)
                scenes = indexer.light_scenes_mgmt({
                    legume_name: legume_input,
                    lgrass_name: lgrass_input,
                    wheat_name: wheat_input,
                })

                lighting.run(
                    scenes=scenes,
                    day=wheat.doy(t_wheat),
                    hour=wheat.hour(t_wheat),
                    parunit="RG",
                    stems=stems,
                )
                light_run_count += 1

                local_gaip = elongwheat_tillering.compute_local_GAIp(
                    scene=lighting.light.to_plantGL(),
                    radius=0.125,
                    target_point=(0.125, 0.125, 0.0),
                    xy_only=True,
                )
                wheat.GAIp = local_gaip
                lgrass.GAIp = local_gaip

                if daylight:
                    par_hour = wheat.energy(t_wheat)
                    wheat.light_results(energy=par_hour, lighting=lighting)
                    lgrass.light_results(energy=par_hour, lighting=lighting)

                if activate_daily:
                    legume.light_results(legume.energy(), lighting)
                    wheat_day_count += 1

                    if wheat.rootdistribtype in ("bound", "profile"):
                        eff_min_depth = min_depth if min_depth is not None else 0.2  # m
                        explo_rate = 0.01  # m/day
                        max_soil_z = soil.soil.dxyz[2][0] * len(soil.soil.dxyz[2])
                        wheat.rooting_depth = min(wheat_day_count * explo_rate + eff_min_depth, max_soil_z)
                        wheat.roots_bound = min(
                            math.ceil(wheat.rooting_depth / soil.soil.dxyz[2][0]),
                            len(soil.soil.dxyz[2]),
                        )

                    soil_legume_inputs = legume.soil_inputs()
                    soil_lgrass_inputs = lgrass.soil_inputs(soil, planter, lighting)
                    soil_wheat_inputs = wheat.soil_inputs(soil, planter, lighting)
                    (
                        N_content_roots_per_plant,
                        roots_length_per_plant_per_soil_layer,
                        plants_soil_parameters,
                        plants_light_interception,
                    ) = indexer.soil_inputs({
                        legume_name: soil_legume_inputs,
                        lgrass_name: soil_lgrass_inputs,
                        wheat_name: soil_wheat_inputs,
                    })

                    soil.run(
                        legume.doy(),
                        N_content_roots_per_plant,
                        roots_length_per_plant_per_soil_layer,
                        plants_soil_parameters,
                        plants_light_interception,
                    )
                    legume.soil_results(soil.results, planter=planter)
                    lgrass.soil_results(soil.results, planter=planter)
                    wheat.soil_results(soil.results[4], planter=planter)

                    histo_restrans_caribu.append(legume.res_trans.copy())
                    legume.run()
                    t_legume += 1

            wheat.run(t_wheat)
            lgrass.run(t_wheat)

        execution_time = int(time.time() - current_time_of_the_system)
        print("\nSimulation run in {}".format(str(datetime.timedelta(seconds=execution_time))))

    finally:
        legume.end()
        lgrass.end(run_postprocessing=run_postprocessing, run_graphs=run_graphs)
        wheat.end(run_postprocessing=run_postprocessing, run_graphs=run_graphs)
        soil.end()

        if histo_restrans_caribu:
            np.save(
                os.path.join(os.path.normpath(out_folder), "historique_restrans_caribu.npy"),
                np.array(histo_restrans_caribu),
            )


if __name__ == "__main__":
    in_folder_legume = "inputs_soil_legume"
    in_folder_wheat = "inputs_fspmwheat"
    out_folder = "outputs/WheatLuzLgrass_LUBBAC_emergence"
    start_lgrass = "18/11/2024"  # can also precede start_wheat (e.g. "01/10/2024")
    start_wheat = "18/11/2024"
    simulation_length = 3430
    id_usm = 2
    writegeo = True
    geostep = 10
    run_postprocessing = True
    run_graphs = True

    simulation(
        in_folder_legume=in_folder_legume,
        in_folder_wheat=in_folder_wheat,
        out_folder=out_folder,
        start_wheat=start_wheat,
        start_lgrass=start_lgrass,
        simulation_length=simulation_length,
        id_usm=id_usm,
        usm_folder="LUBBAC",
        min_depth=0.01,
        GAIc=0.11,
        writegeo=writegeo,
        geostep=geostep,
        run_graphs=run_graphs,
        run_postprocessing=run_postprocessing,
    )
