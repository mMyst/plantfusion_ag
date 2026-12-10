from plantfusion.adel_wheat_wrapper import Wheat_wrapper
from plantfusion.indexer import Indexer
from plantfusion.planter import Planter

"""
    Post-processing script of CN_wheat raw outputs
    generates postrocessing graphs and tables

    The cn wheat instance is just an empty wrapper to be able to use post-processing functions
    end() skips the model run and calls all post-processing functions from already existing outputs
    The folder path corresponds to the output folder of a previous CN_wheat simulation at the highest level (i.e. outputs/cnwheat_default)

    /!\ The only thing about the facade that matters is to provide the same meteo file name as used in the simulation as it is used in graphs
      

"""      

def w_postpro(out_folder, meteo_file =  "meteo_Ljutovac2002.csv", run_postprocessing=True, run_graphs=True):
    in_folder = r'C:\Users\agrumel\Code\Python_Ecophy\plantfusion_ag\inputs_fspmwheat'
    plants_name = "wheat"
    index_log = Indexer(global_order=[plants_name], wheat_names=[plants_name])
    N_fertilizations = {2016: 357143, 2520: 1000000}
    tillers_replications = {"T1": 0.5, "T2": 0.5, "T3": 0.5, "T4": 0.5}
    plant_density = {1: 250}
    sky = [4, 5, "soc"]
    RERmax_vegetative_stages_example = {
        "elongwheat": {
            "RERmax": {5: 3.35e-06, 6: 2.1e-06, 7: 2.0e-06, 8: 1.83e-06, 9: 1.8e-06, 10: 1.65e-06, 11: 1.56e-06}
        }
    }
    senescwheat_timestep = 1
    light_timestep = 4

    planter = Planter(generation_type="default", indexer=index_log, inter_rows=0.15, plant_density=plant_density)

    wheat = Wheat_wrapper(
        in_folder=in_folder,
        out_folder=out_folder,
        planter=planter,
        indexer=index_log,
        external_soil_model=False,
        nitrates_uptake_forced=False,
        METEO_FILENAME =meteo_file,
        N_fertilizations=N_fertilizations,
        tillers_replications=tillers_replications,
        update_parameters_all_models=RERmax_vegetative_stages_example,
        SENESCWHEAT_TIMESTEP=senescwheat_timestep,
        LIGHT_TIMESTEP=light_timestep,
    )

    wheat.end(simu_ran=False, run_postprocessing=run_postprocessing, run_graphs=run_graphs)

if __name__ == "__main__":
    #default folder : r'C:\Users\agrumel\Code\Python_Ecophy\plantfusion_ag\outputs\cnwheat_default'
    out_folder = r'C:\Users\agrumel\Code\Python_Ecophy\plantfusion_ag\outputs\wheat_LUBBAC_emergence'
    out_folder = r"C:\Users\agrumel\Code\Python_Ecophy\plantfusion_ag\outputs\Wheat_LUBBAC_testsoilN"
    out_folder = r"C:\Users\agrumel\Documents\Data\Sorties GxGxM\1_GAIc0.11_autoreg0"
    out_folder = r"C:\Users\agrumel\Documents\Data\Simul LUBBAC\Wheat_LUBBAC_AdelChapitre_vf"

    # w_postpro(out_folder, meteo_file='meteo_Ljutovac2002_since_sowing_on_19981015.csv',run_postprocessing=True, run_graphs=True)
    w_postpro(out_folder, meteo_file='LUBBAC_H_24_25_capteurs.csv',run_postprocessing=True, run_graphs=True)
#'LUBBAC_H_24_25_capteurs.csv'