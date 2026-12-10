"""
    contains L_grass_wrapper class for coupling the L-Grass FSPM
    (https://github.com/openalea-incubator/lgrass) within PlantFusion simulations.

"""

import os
import csv
import math
import random
import warnings
from collections import deque
from copy import deepcopy

import numpy
import pandas
import matplotlib.pyplot as plt
import openalea.plantgl.all as pgl
from openalea.lpy import Lsystem

import lgrass
from lgrass import flowering_functions

from plantfusion.indexer import Indexer
from plantfusion.planter import Planter
from plantfusion.utils import create_child_folder, save_df_to_csv


def _ensure_pandas_append_compat():
    """Provide a lightweight DataFrame.append shim on pandas >= 2.0 for upstream lgrass.lpy."""
    if not hasattr(pandas.DataFrame, "append"):
        def _compat_append(self, other, ignore_index=False, verify_integrity=False, sort=False):
            if isinstance(other, dict):
                other_df = pandas.DataFrame([other])
            elif isinstance(other, pandas.Series):
                other_df = other.to_frame().T
            else:
                other_df = other
            return pandas.concat([self, other_df], ignore_index=ignore_index, sort=sort)

        pandas.DataFrame.append = _compat_append


class L_grass_wrapper(object):
    """Wrapper for the L-Grass FSPM (perennial ryegrass morphogenesis, phenology and C allocation).

    Designed to follow the same simulation lifecycle and coupling conventions as
    :class:`plantfusion.adel_wheat_wrapper.Wheat_wrapper` (hourly growth step ``dt = 1`` h)
    and :class:`plantfusion.l_egume_wrapper.L_egume_wrapper` (L-Py multi-plant architecture):

    * **Lighting** (:class:`plantfusion.light_wrapper.Light_wrapper`):
      ``light_inputs()`` exports the 3D above-ground PlantGL scene rescaled from ``mm`` to ``m``
      while preserving L-string organ IDs; ``light_results()`` maps CARIBU/RATP organ outputs
      back to individual L-Grass plants/tillers, updates ``epsi`` for ``soil3ds`` and computes
      assimilate supply ``Ray`` / ``BiomProd``.
    * **Soil** (:class:`plantfusion.soil_wrapper.Soil_wrapper`):
      ``soil_inputs()`` returns the 4-tuple expected by ``Indexer.soil_inputs`` and ``Soil_wrapper.run``
      (root N content, 3D voxelized root lengths per plant, ``soil3ds`` plant parameters, and
      per-plant light interception ``epsi``); ``soil_results()`` ingests ``soil.results`` (or
      ``soil.results[4]``) to update plant water/N status.
    * **Stepping**:
      ``run(t_wheat)`` advances the L-system by one hourly step (synchronizing cleanly with
      ``Wheat_wrapper.run`` and automatically completing L-Grass's internal 4-step defoliation
      micro-cycle whenever a cut occurs so simulation time never drifts). ``run_day()`` (or
      ``derive(steps=24)``) advances a full 24-hour day for daily-only simulation phases.

    Parameters
    ----------
    name : str, optional
        Name of the FSPM instance in ``Indexer``, by default ``"lgrass"``.
    indexer : Indexer, optional
        Indexer listing all FSPM instances in the simulation, by default ``Indexer()``.
    in_folder : str, optional
        Input directory containing plant parameters, meteo and/or ``sol2.txt``. Any file not found
        in ``in_folder`` falls back to the default ``inputs/`` shipped with ``lgrass``.
    out_folder : str, optional
        Root output folder; writes into ``<out_folder>/<name>/{brut,postprocessing,graphs}``,
        by default ``None``.
    planter : Planter, optional
        Planter managing plant positions and soil domain (supports ``"forced"``, ``"random"``,
        ``"row"`` and ``"default"``), by default ``None``.
    caribu_scene : bool, optional
        Filter out underground root / helper modules from ``light_inputs()``, by default ``True``.
    external_soil_model : bool, optional
        Enable external ``soil3ds`` coupling via ``Soil_wrapper``, by default ``False``.
    PLANT_PARAMETERS_FILENAME : str, optional
        Excel file containing genotype and ``Management`` sheets, by default
        ``"Parametre_plante_Lgrass.xls"``.
    genotype_sheet : str or list of str, optional
        Sheet name(s) in ``PLANT_PARAMETERS_FILENAME`` for plant morphogenetic parameters
        (e.g. ``"FC"`` or ``"FL"``), by default ``"FC"``.
    MANAGEMENT_SHEETNAME : str, optional
        Management/allometry sheet name in ``PLANT_PARAMETERS_FILENAME``, by default ``"Management"``.
    ROOT_SOIL_FILENAME : str, optional
        Mechanical soil horizon file used by L-Grass 3D roots, by default ``"sol2.txt"``.
    METEO_FILENAME : str, optional
        Meteorological file (supports native L-Grass daily CSV, CN-Wheat hourly CSV such as
        ``LUBBAC_H_24_25_capteurs.csv``, or Soil3DS/L-egume daily ``.xls``/``.xlsx``),
        by default ``"meteo_file.csv"``.
    METEO_SHEETNAME : str, optional
        Sheet name when ``METEO_FILENAME`` is an Excel workbook, by default ``None`` (first sheet).
    sowing_date : str, optional
        Emergence/sowing start date (accepts ``"YYYY_MM_DD"``, ``"YYYY-MM-DD"`` or ``"DD/MM/YYYY"``),
        by default ``"2018_11_13"``.
    site : str, optional
        Site filter when reading multi-site L-Grass meteo CSVs, by default ``"LUSIGNAN"``.
    coordinates : list of float, optional
        ``[latitude_deg, longitude_deg, elevation_m]`` used for offline astronomical photoperiod
        computation when ``daylength`` is absent from the meteo file, by default ``[46.4, 0.0, 0.0]``.
    SOIL_PARAMETERS_FILENAME : str, optional
        Excel file containing ``soil3ds`` plant uptake parameters, by default ``""``.
    SOIL_PARAMETERS_SHEETNAME : str, optional
        Sheet name in ``SOIL_PARAMETERS_FILENAME`` (falls back gracefully to default ryegrass
        parameters if not found), by default ``"RGA"``.
    update_parameters : dict, optional
        Dictionary overriding model parameters. Keys may directly match entries in ``ParamP``,
        ``paramManagement``, ``flowering_model.param`` or L-system attributes, or be grouped under
        ``{"ParamP": {...}, "paramManagement": {...}, "flowering": {...}, "lsystem": {...}}``.
    dt : float, optional
        Model timestep in hours, by default ``1``.
    LIGHT_TIMESTEP : int, optional
        Number of hourly steps between radiative balance runs when ``L_grass_wrapper`` drives the
        main loop, by default ``4``.
    option_tallage : bool, optional
        Activate tillering, by default ``True``.
    option_senescence : bool, optional
        Activate leaf senescence, by default ``True``.
    option_floraison : bool, optional
        Activate vernalization, photoperiodic floral induction and heading (L-Grass-F),
        by default ``False``.
    option_profile : str, optional
        Potential leaf length profile (``"triangular"`` or ``"plateau"``), by default ``"triangular"``.
    option_racine : str, optional
        ``"SansRacines"`` (default, fast C partitioning to root biomass) or ``"AvecRacines"``.
    option_tiller_regression : bool, optional
        Activate light-driven young tiller mortality, by default ``False``.
    option_morphogenetic_regulation_by_carbon : bool, optional
        Regulate hourly leaf/root growth from intercepted PAR (``Ray * RUE``) using a 24-hour
        rolling assimilate pool, by default ``False``.
    RUE : float, optional
        Radiation Use Efficiency in ``g DM . MJ PAR^-1`` when carbon regulation is active,
        by default ``2.0``.
    cutting_height : float, optional
        Automatic defoliation trigger height in ``mm``, by default ``None``.
    cutting_dates : str or list, optional
        Scheduled cutting dates (``"YYYY_MM_DD"`` separated by ``"x"``, or list of date strings),
        by default ``None``.
    cutting_end : str, optional
        Last allowed cutting date (``"YYYY_MM_DD"``), by default ``None``.
    rootdistribtype : str, optional
        Root length distribution into ``soil3ds`` voxels: ``"profile"``, ``"homogeneous"``,
        ``"column"``, ``"bound"`` or ``"3d"``, by default ``"profile"``.
    SRL : float, optional
        Specific Root Length in ``m . g^-1`` used to convert L-Grass ``Biomasse_racinaire`` into
        root length per voxel, by default ``180.0``.
    min_root_depth : float, optional
        Initial rooting front depth in ``m``, by default ``0.05``.
    root_explo_rate : float, optional
        Daily downward root front progression rate in ``m . day^-1`` when ``rooting_depth`` is
        managed automatically, by default ``0.008``.
    init_N_content_roots : float, optional
        Initial root nitrogen concentration (``% DM``) provided to ``soil3ds``, by default ``1.2``.
    option_water_stress : bool, optional
        Modulate RUE/assimilate supply with ``soil3ds`` FTSW water stress, by default ``False``.
    option_N_stress : bool, optional
        Modulate RUE/assimilate supply with root N status from ``soil3ds``, by default ``False``.
    random_azimuth : bool, optional
        Assign random initial plant azimuths ``[0, 360)`` instead of fixed ``45°``,
        by default ``True``.
    seed : int, optional
        Random seed for reproducibility, by default ``0``.
    """

    PAR_MICROMOL_PER_JOULE = 4.6
    HOUR_TO_SECOND = 3600.0
    SHOOT_GEOMETRY_MODULES = ("Feuille", "Entrenoeud", "EntrenoeudEpi", "Epillet")
    ROOT_AND_HELPER_MODULES = ("tip", "segment", "racine", "bourgeonRoot", "Site", "SegFeuille")

    DEFAULT_SOIL3DS_PARAMS = {
        "Vmax1": 0.0018,
        "Vmax2": 0.05,
        "Kmax1": 180.0,
        "Kmax2": 25000.0,
        "treshminN": 0.8,
        "treshmaxN": 2.2,
        "WaterTreshGs": 0.4,
        "WaterTreshExp": 0.6,
        "leafAlbedo": 0.15,
        "treshEffRootsN": 1000000.0,
    }

    def __init__(
        self,
        name="lgrass",
        indexer=Indexer(),
        in_folder="",
        out_folder=None,
        planter=None,
        caribu_scene=True,
        external_soil_model=False,
        PLANT_PARAMETERS_FILENAME="Parametre_plante_Lgrass.xls",
        genotype_sheet="FC",
        MANAGEMENT_SHEETNAME="Management",
        ROOT_SOIL_FILENAME="sol2.txt",
        METEO_FILENAME="meteo_file.csv",
        METEO_SHEETNAME=None,
        sowing_date="2018_11_13",
        site="LUSIGNAN",
        coordinates=None,
        SOIL_PARAMETERS_FILENAME="",
        SOIL_PARAMETERS_SHEETNAME="RGA",
        update_parameters=None,
        dt=1,
        LIGHT_TIMESTEP=4,
        option_tallage=True,
        option_senescence=True,
        option_floraison=False,
        option_profile="triangular",
        option_racine="SansRacines",
        option_tiller_regression=False,
        option_morphogenetic_regulation_by_carbon=False,
        RUE=2.0,
        cutting_height=None,
        cutting_dates=None,
        cutting_end=None,
        rootdistribtype="profile",
        SRL=180.0,
        min_root_depth=0.05,
        root_explo_rate=0.008,
        init_N_content_roots=1.2,
        option_water_stress=False,
        option_N_stress=False,
        random_azimuth=True,
        seed=0,
    ) -> None:
        _ensure_pandas_append_compat()

        self.name = name
        self.indexer = indexer
        self.planter = planter
        self.caribu_scene = caribu_scene
        self.external_soil_model = external_soil_model
        self.dt = float(dt)
        self.LIGHT_TIMESTEP = int(LIGHT_TIMESTEP)
        self.SENESCWHEAT_TIMESTEP = int(max(1, round(self.dt)))  # convenience compatibility for hourly loops
        self.RUE = float(RUE)
        self.seed = seed
        self.random_azimuth = random_azimuth
        self.coordinates = list(coordinates) if coordinates is not None else [46.4, 0.0, 0.0]
        self.site = site
        self.sowing_date_raw = sowing_date
        self.sowing_datetime = self._parse_flexible_date(sowing_date)

        # Mixed-canopy local/global GAI override for tillering self-regulation (analogous to Wheat_wrapper.GAIp)
        self.GAIp = None
        self.last_year_doy = 0

        # Index resolution in Indexer (works with lgrass_names, other_names, or global_order)
        if name in indexer.global_order:
            self.global_index = indexer.global_order.index(name)
        else:
            self.global_index = 0
        self.lgrass_index = indexer.lgrass_names.index(name) if name in getattr(indexer, "lgrass_names", []) else None
        self.other_index = indexer.other_names.index(name) if name in indexer.other_names else None

        # Output directory hierarchy (<out_folder>/<name>/{brut,postprocessing,graphs})
        self.in_folder = os.path.normpath(in_folder) if in_folder else ""
        self.lgrass_pkg_dir = lgrass.__path__[0]
        self.default_inputs_dir = os.path.join(self.lgrass_pkg_dir, "inputs")

        if out_folder is not None:
            out_folder_norm = os.path.normpath(out_folder)
            os.makedirs(out_folder_norm, exist_ok=True)
            self.out_folder = os.path.join(out_folder_norm, name)
            os.makedirs(self.out_folder, exist_ok=True)
            create_child_folder(self.out_folder, "brut")
            create_child_folder(self.out_folder, "postprocessing")
            create_child_folder(self.out_folder, "graphs")
            self.brut_folder = os.path.join(self.out_folder, "brut")
            self.postpro_folder = os.path.join(self.out_folder, "postprocessing")
            self.graphs_folder = os.path.join(self.out_folder, "graphs")
        else:
            self.out_folder = ""
            self.brut_folder = ""
            self.postpro_folder = ""
            self.graphs_folder = ""

        # Resolve plant positions, density and domain from Planter
        self.domain = None
        self.positions, self.plant_density_m2 = self._resolve_positions_and_domain(planter)
        self.nb_plants = len(self.positions)
        self.number_of_plants = self.nb_plants

        if planter is not None and self.global_index < len(planter.number_of_plants):
            planter.number_of_plants[self.global_index] = self.nb_plants
            self.index_in_global_plants = [
                sum(planter.number_of_plants[: self.global_index]),
                sum(planter.number_of_plants[: self.global_index + 1]),
            ]
        else:
            self.index_in_global_plants = [0, self.nb_plants]

        if self.domain is not None:
            dx = max(1e-6, float(self.domain[1][0] - self.domain[0][0]))
            dy = max(1e-6, float(self.domain[1][1] - self.domain[0][1]))
            self.domain_area = dx * dy
        else:
            self.domain_area = self.nb_plants / max(self.plant_density_m2, 1.0)

        # Load L-Py Lsystem safely regardless of caller working directory
        self.__load_lsystem()

        # Load plant & management parameters + soil2.txt mechanical horizons
        self._configure_parameters(
            plant_param_filename=PLANT_PARAMETERS_FILENAME,
            genotype_sheet=genotype_sheet,
            management_sheet=MANAGEMENT_SHEETNAME,
            root_soil_filename=ROOT_SOIL_FILENAME,
            option_tallage=option_tallage,
            option_senescence=option_senescence,
            option_floraison=option_floraison,
            option_profile=option_profile,
            option_racine=option_racine,
            option_tiller_regression=option_tiller_regression,
            option_morphogenetic_regulation_by_carbon=option_morphogenetic_regulation_by_carbon,
            cutting_height=cutting_height,
            cutting_dates=cutting_dates,
            cutting_end=cutting_end,
            update_parameters=update_parameters,
        )

        # Load meteorological data (hourly CSV, daily Soil3DS xls, or native L-Grass daily CSV)
        self.meteo = None  # hourly DataFrame when an hourly meteo CSV is provided (like Wheat_wrapper.meteo)
        self.start_time = 0
        self.meteo_daily = self._load_meteo(METEO_FILENAME, METEO_SHEETNAME)

        # Soil3DS coupling attributes
        self.rootdistribtype = rootdistribtype
        self.SRL = float(SRL)
        self.min_root_depth = float(min_root_depth)
        self.root_explo_rate = float(root_explo_rate)
        self.rooting_depth = float(min_root_depth)
        self.roots_bound = 1
        self._auto_root_depth = True
        self.days_elapsed = 0
        self.option_water_stress = option_water_stress
        self.option_N_stress = option_N_stress

        self.soil_parameters = self._load_soil3ds_parameters(
            SOIL_PARAMETERS_FILENAME, SOIL_PARAMETERS_SHEETNAME
        )
        self.N_content_roots = [float(init_N_content_roots)] * self.nb_plants
        self.plant_N_g = [0.0] * self.nb_plants
        self._plant_N_initialized = [False] * self.nb_plants
        self.ftsw = [1.0] * self.nb_plants
        self.transp = [0.0] * self.nb_plants
        self.act_Nuptake_plt = [0.0] * self.nb_plants
        self.water_stress_factor = [1.0] * self.nb_plants
        self.N_stress_factor = [1.0] * self.nb_plants
        self.results_soil = None
        self._last_soil_wrapper = None

        # Radiative coupling buffers
        self.epsi = [0.0] * self.nb_plants
        self.plant_ei_area = [0.0] * self.nb_plants
        self.plant_eabs_area = [0.0] * self.nb_plants
        self.tiller_ei = {}
        self.last_step_par_mj = [0.0] * self.nb_plants
        self.daily_par_mj = [0.0] * self.nb_plants
        self._steps_per_day = max(1, int(round(24.0 / self.dt)))
        self._ray_24h_buffers = [
            deque([0.0] * self._steps_per_day, maxlen=self._steps_per_day)
            for _ in range(self.nb_plants)
        ]
        self._light_updated_this_step = False

        # Daily history log for postprocessing
        self.daily_history = []
        self._derivation_counter = 0
        self._closed = False

        # Initialize L-system runtime globals and spawn plants at their Planter coordinates
        self._initialize_lsystem_state()

    # -------------------------------------------------------------------------
    # Initialization helpers
    # -------------------------------------------------------------------------

    def __load_lsystem(self):
        """Instantiate ``lgrass.lpy`` inside the package folder so relative ``inputs/`` loads succeed."""
        lpy_filename = os.path.join(self.lgrass_pkg_dir, "lgrass.lpy")
        prev_cwd = os.getcwd()
        try:
            os.chdir(self.lgrass_pkg_dir)
            self.lsystem = Lsystem(lpy_filename)
        finally:
            os.chdir(prev_cwd)

    def _resolve_input_file(self, filename):
        """Resolve an input file against ``in_folder`` first, then direct path, then ``lgrass/inputs``."""
        if not filename:
            return ""
        candidates = []
        if self.in_folder:
            candidates.append(os.path.join(self.in_folder, filename))
        candidates.append(os.path.normpath(filename))
        candidates.append(os.path.join(self.default_inputs_dir, os.path.basename(filename)))
        for path in candidates:
            if os.path.isfile(path):
                return path
        raise FileNotFoundError(
            f"L_grass_wrapper ({self.name}): could not locate input file '{filename}'. "
            f"Checked: {candidates}"
        )

    @staticmethod
    def _parse_flexible_date(date_val):
        """Parse ``YYYY_MM_DD``, ``YYYY-MM-DD`` or ``DD/MM/YYYY`` into a normalized Timestamp."""
        if isinstance(date_val, pandas.Timestamp):
            return date_val.normalize()
        s = str(date_val).strip()
        for fmt in ("%Y_%m_%d", "%Y-%m-%d", "%d/%m/%Y", "%Y/%m/%d"):
            try:
                return pandas.to_datetime(s, format=fmt).normalize()
            except (ValueError, TypeError):
                continue
        return pandas.to_datetime(s, dayfirst=("/" in s and s.index("/") <= 2)).normalize()

    def _resolve_positions_and_domain(self, planter):
        """Extract plant 3D coordinates (in meters) and stand density from ``Planter``."""
        default_density = 400.0
        if planter is None:
            side = math.sqrt(1.0 / default_density)
            self.domain = ((0.0, 0.0), (side, side))
            return [(0.5 * side, 0.5 * side, 0.0)], default_density

        self.domain = planter.domain
        gen_type = planter.generation_type

        if self.name in planter.plant_density:
            density = max(1.0, float(planter.plant_density[self.name]))
        elif 1 in planter.plant_density:
            density = max(1.0, float(planter.plant_density[1]))
        else:
            density = default_density

        positions = []
        if "forced" in gen_type:
            if self.lgrass_index is not None and self.lgrass_index < len(getattr(planter, "lgrass_positions", [])):
                positions = list(planter.lgrass_positions[self.lgrass_index])
            elif self.other_index is not None and self.other_index < len(planter.other_positions):
                positions = list(planter.other_positions[self.other_index])
            elif self.name in planter.positions_grid:
                positions = list(planter.positions_grid[self.name])

        elif gen_type == "random":
            if self.lgrass_index is not None:
                positions = list(planter.generate_random_lgrass(self.lgrass_index, seed=self.seed))
            elif self.other_index is not None:
                positions = list(planter.generate_random_other(self.other_index, seed=self.seed))

        elif gen_type == "row":
            if self.lgrass_index is not None:
                positions = list(planter.generate_row_lgrass(self.lgrass_index, seed=self.seed))
            elif self.other_index is not None:
                positions = list(planter.generate_row_other(self.other_index, seed=self.seed))

        # Default mode or fallback if no positions were populated yet
        if not positions:
            nb_plt = 0
            if self.global_index < len(planter.number_of_plants):
                nb_plt = int(planter.number_of_plants[self.global_index])
            if self.domain is None:
                nb_plt = max(1, nb_plt if nb_plt > 0 else 1)
                side = math.sqrt(nb_plt / density)
                self.domain = ((0.0, 0.0), (side, side))
                planter.domain = self.domain
            dom_dx = float(self.domain[1][0] - self.domain[0][0])
            dom_dy = float(self.domain[1][1] - self.domain[0][1])
            if nb_plt <= 0:
                nb_plt = max(1, int(round(dom_dx * dom_dy * density)))
            nx = max(1, int(math.ceil(math.sqrt(nb_plt * dom_dx / max(dom_dy, 1e-6)))))
            ny = max(1, int(math.ceil(nb_plt / nx)))
            step_x = dom_dx / nx
            step_y = dom_dy / ny
            for ix in range(nx):
                for iy in range(ny):
                    if len(positions) >= nb_plt:
                        break
                    positions.append(
                        (
                            float(self.domain[0][0] + (ix + 0.5) * step_x),
                            float(self.domain[0][1] + (iy + 0.5) * step_y),
                            0.0,
                        )
                    )
            if self.lgrass_index is not None and hasattr(planter, "lgrass_positions"):
                planter.lgrass_positions[self.lgrass_index] = positions
            elif self.other_index is not None and self.other_index < len(planter.other_positions):
                planter.other_positions[self.other_index] = positions

        if self.domain is not None:
            area = max(1e-6, (self.domain[1][0] - self.domain[0][0]) * (self.domain[1][1] - self.domain[0][1]))
            density = len(positions) / area

        return positions, density

    def _configure_parameters(
        self,
        plant_param_filename,
        genotype_sheet,
        management_sheet,
        root_soil_filename,
        option_tallage,
        option_senescence,
        option_floraison,
        option_profile,
        option_racine,
        option_tiller_regression,
        option_morphogenetic_regulation_by_carbon,
        cutting_height,
        cutting_dates,
        cutting_end,
        update_parameters,
    ):
        """Load Excel plant/management tables, ``sol2.txt`` and user parameter overrides."""
        param_path = self._resolve_input_file(plant_param_filename)

        if isinstance(genotype_sheet, (list, tuple)):
            sheets = list(genotype_sheet)
            if len(sheets) < self.nb_plants:
                sheets = (sheets * ((self.nb_plants // len(sheets)) + 1))[: self.nb_plants]
        else:
            sheets = [genotype_sheet] * self.nb_plants

        sheet_cache = {}
        param_p_list = []
        for sh_name in sheets:
            if sh_name not in sheet_cache:
                df_p = pandas.read_excel(param_path, sheet_name=sh_name)
                sheet_cache[sh_name] = dict(zip(df_p["name"], df_p["value"]))
            param_p_list.append(deepcopy(sheet_cache[sh_name]))

        df_mng = pandas.read_excel(param_path, sheet_name=management_sheet)
        param_management = dict(zip(df_mng["name"], df_mng["value"]))

        # Load mechanical soil layers for 3D roots (sol2.txt)
        sol_path = self._resolve_input_file(root_soil_filename)
        sol_rows = []
        with open(sol_path, "r") as f_sol:
            reader = csv.reader(f_sol, delimiter="\t")
            for idx, row in enumerate(reader):
                if idx > 0 and row:
                    sol_rows.append(row)

        flw_model = flowering_functions.FloweringFunctions()

        # Apply optional overrides
        if update_parameters:
            paramp_overrides = update_parameters.get("ParamP", {})
            mng_overrides = update_parameters.get("paramManagement", {})
            flw_overrides = update_parameters.get("flowering", {})
            lsys_overrides = update_parameters.get("lsystem", {})

            for k, v in update_parameters.items():
                if k in ("ParamP", "paramManagement", "flowering", "lsystem"):
                    continue
                if k == "value_C":
                    paramp_overrides["C"] = v
                elif k == "daily_vern_rate":
                    flw_overrides["daily_vern_increment"] = v
                elif k in param_p_list[0]:
                    paramp_overrides[k] = v
                elif k in param_management:
                    mng_overrides[k] = v
                elif hasattr(flw_model.param, k):
                    flw_overrides[k] = v
                else:
                    lsys_overrides[k] = v

            for p_dict in param_p_list:
                p_dict.update(paramp_overrides)
            param_management.update(mng_overrides)
            for k, v in flw_overrides.items():
                if k == "daily_vern_rate":
                    k = "daily_vern_increment"
                setattr(flw_model.param, k, v)
        else:
            lsys_overrides = {}

        # Push parameters onto self.lsystem
        self.lsystem.ParamP = param_p_list
        self.lsystem.paramManagement = param_management
        self.lsystem.Sol = sol_rows
        self.lsystem.nb_plantes = self.nb_plants
        self.lsystem.Densite = self.plant_density_m2
        self.spacing_mm = 10.0 * math.sqrt(10000.0 / max(self.plant_density_m2, 1e-6))
        self.lsystem.Espacement = self.spacing_mm
        self.lsystem.NBlignes = 1
        self.lsystem.NBcolonnes = self.nb_plants
        self.lsystem.posPlante = [[0, j] for j in range(self.nb_plants)]
        self.lsystem.genotype = [0] * self.nb_plants

        self.lsystem.dt = self.dt
        self.lsystem.seed = self.seed
        self.lsystem.flowering_model = flw_model
        self.lsystem.option_tallage = bool(option_tallage)
        self.lsystem.option_senescence = bool(option_senescence)
        self.lsystem.option_floraison = bool(option_floraison)
        self.lsystem.option_profile = option_profile
        self.lsystem.OptionRacine = option_racine
        self.lsystem.option_caribu = "Off"  # Radiative balance is managed externally by Light_wrapper
        self.lsystem.option_tiller_regression = bool(option_tiller_regression)
        self.lsystem.option_mophogenetic_regulation_by_carbone = bool(
            option_morphogenetic_regulation_by_carbon
        )
        self.option_morphogenetic_regulation_by_carbon = bool(
            option_morphogenetic_regulation_by_carbon
        )
        self.option_tiller_regression = bool(option_tiller_regression)
        self.lsystem.RUE = self.RUE
        self.lsystem.cutting_height = cutting_height
        self.lsystem.cutting_end = cutting_end
        self.lsystem.cutting_dates = cutting_dates
        self.lsystem.site = self.site
        self.lsystem.option_graphic_outputs = False

        if self.brut_folder:
            self.lsystem.OUTPUTS_DIRPATH = self.brut_folder
            self.lsystem.GRAPHS_DIRPATH = self.graphs_folder

        for k, v in lsys_overrides.items():
            setattr(self.lsystem, k, v)

    @staticmethod
    def _compute_daylength_hours(dates_series, latitude_deg, longitude_deg=0.0, elevation_m=0.0):
        """Compute daily photoperiod (h) offline using ``ephem`` (or solar declination fallback)."""
        try:
            import ephem
            from datetime import datetime as _dt, timedelta as _td

            obs = ephem.Observer()
            obs.lat = str(latitude_deg)
            obs.lon = str(longitude_deg)
            obs.elev = float(elevation_m)

            daylengths = []
            for d in pandas.to_datetime(dates_series):
                obs.date = d.to_pydatetime() + _td(hours=12)
                sunrise = _dt.strptime(str(obs.previous_rising(ephem.Sun())), "%Y/%m/%d %H:%M:%S")
                sunset = _dt.strptime(str(obs.next_setting(ephem.Sun())), "%Y/%m/%d %H:%M:%S")
                daylengths.append((sunset - sunrise).seconds / 3600.0)
            return daylengths
        except Exception:
            lat_rad = math.radians(float(latitude_deg))
            doy_vals = pandas.to_datetime(dates_series).dt.dayofyear.to_numpy(dtype=float)
            decl = 0.409 * numpy.sin(2.0 * math.pi / 365.0 * doy_vals - 1.39)
            cos_ws = numpy.clip(-math.tan(lat_rad) * numpy.tan(decl), -1.0, 1.0)
            return (24.0 / math.pi * numpy.arccos(cos_ws)).tolist()

    def _load_meteo(self, meteo_filename, meteo_sheetname=None):
        """Load and normalize meteorological inputs into L-Grass's daily table (+ optional hourly table)."""
        meteo_path = self._resolve_input_file(meteo_filename)
        ext = os.path.splitext(meteo_path)[1].lower()

        if ext in (".xls", ".xlsx"):
            sheet = 0 if meteo_sheetname is None else meteo_sheetname
            raw_df = pandas.read_excel(meteo_path, sheet_name=sheet)
        else:
            raw_df = pandas.read_csv(meteo_path)
            if len(raw_df.columns) == 1 and ";" in raw_df.columns[0]:
                raw_df = pandas.read_csv(meteo_path, sep=";")

        cols = set(raw_df.columns)

        # Case 1: CN-Wheat hourly CSV format (e.g. LUBBAC_H_24_25_capteurs.csv)
        if {"air_temperature", "PARi"}.issubset(cols) or "hour" in cols:
            hourly_df = raw_df.copy()
            if "t" in hourly_df.columns:
                hourly_df = hourly_df.set_index("t", drop=False)
            if "Date" in hourly_df.columns:
                parsed_dates = hourly_df["Date"].apply(self._parse_flexible_date)
            elif {"AN", "MOIS", "JOUR"}.issubset(cols):
                parsed_dates = pandas.to_datetime(
                    dict(year=hourly_df["AN"], month=hourly_df["MOIS"], day=hourly_df["JOUR"])
                )
            elif {"year", "month", "day"}.issubset(cols):
                parsed_dates = pandas.to_datetime(hourly_df[["year", "month", "day"]])
            else:
                raise ValueError(f"Cannot infer dates from hourly meteo file: {meteo_path}")

            hourly_df["_parsed_date"] = parsed_dates
            if "DOY" in hourly_df.columns:
                h_doy = hourly_df["DOY"].to_numpy(dtype=int)
                h_cum = numpy.empty_like(h_doy)
                h_offset = 0
                if len(h_doy) > 0:
                    h_cum[0] = h_doy[0]
                    for idx in range(1, len(h_doy)):
                        if h_doy[idx] < h_doy[idx - 1]:
                            h_offset += int(h_doy[idx - 1])
                        h_cum[idx] = h_doy[idx] + h_offset
                hourly_df["DOY_soil3ds"] = h_cum
            self.meteo = hourly_df

            matching = hourly_df[hourly_df["_parsed_date"] >= self.sowing_datetime]
            if matching.empty:
                raise ValueError(
                    f"sowing_date ({self.sowing_date_raw}) is after the end of meteo file {meteo_path}."
                )
            self.start_time = int(matching.index[0])

            daily_df = (
                hourly_df.groupby("_parsed_date", as_index=False)
                .agg(
                    mean_temperature=("air_temperature", "mean"),
                    DOY=("DOY", "first") if "DOY" in cols else ("air_temperature", "count"),
                    PARi_sum=("PARi", "sum") if "PARi" in cols else ("air_temperature", "count"),
                )
                .rename(columns={"_parsed_date": "date"})
                .sort_values("date")
                .reset_index(drop=True)
            )
            if "DOY" not in cols:
                daily_df["DOY"] = daily_df["date"].dt.dayofyear
            if "PARi" in cols:
                daily_df["PAR_incident"] = (
                    daily_df["PARi_sum"] * self.HOUR_TO_SECOND / self.PAR_MICROMOL_PER_JOULE * 1e-6
                )
            else:
                daily_df["PAR_incident"] = 5.0
            daily_df.drop(columns=["PARi_sum"], inplace=True)
            daily_df["site"] = self.site

        # Case 2: Soil3DS / L-egume daily Excel/CSV format (e.g. LUBBAC_D_24_25_capteurs.xls)
        elif "TmoyDay" in cols:
            df_s = raw_df.copy()
            if {"year", "month", "day"}.issubset(cols):
                df_s["date"] = pandas.to_datetime(df_s[["year", "month", "day"]]).dt.normalize()
            elif "Date" in cols:
                df_s["date"] = df_s["Date"].apply(self._parse_flexible_date)
            else:
                raise ValueError(f"Cannot infer calendar dates from Soil3DS meteo file: {meteo_path}")

            daily_df = pandas.DataFrame({
                "date": df_s["date"],
                "DOY": df_s["DOY"].astype(int) if "DOY" in cols else df_s["date"].dt.dayofyear,
                "mean_temperature": pandas.to_numeric(df_s["TmoyDay"], errors="coerce"),
                # In soil3ds, RG is in J.cm-2.d-1 -> * 0.01 MJ.m-2.d-1; PAR = 0.48 * RG
                "PAR_incident": (
                    0.48 * pandas.to_numeric(df_s["RG"], errors="coerce") * 0.01
                    if "RG" in cols
                    else 5.0
                ),
                "site": self.site,
            }).sort_values("date").reset_index(drop=True)

        # Case 3: Native L-Grass daily CSV format (date, mean_temperature, [daylength], site, [PAR_incident], [Cut])
        else:
            daily_df = raw_df.copy()
            if "site" in daily_df.columns and self.site in set(daily_df["site"].dropna().unique()):
                daily_df = daily_df[daily_df["site"] == self.site].copy()
            daily_df["date"] = daily_df["date"].apply(self._parse_flexible_date)
            daily_df = daily_df.sort_values("date").reset_index(drop=True)
            if "DOY" not in daily_df.columns:
                if "doy" in daily_df.columns:
                    daily_df["DOY"] = daily_df["doy"].astype(int)
                else:
                    daily_df["DOY"] = daily_df["date"].dt.dayofyear
            if "PAR_incident" not in daily_df.columns or daily_df["PAR_incident"].isna().all():
                daily_df["PAR_incident"] = 5.0
            else:
                daily_df["PAR_incident"] = pandas.to_numeric(
                    daily_df["PAR_incident"], errors="coerce"
                ).fillna(5.0)
            if "site" not in daily_df.columns:
                daily_df["site"] = self.site

        # Clean missing/negative temperatures & slice from sowing_date (mirroring lgrass.meteo_ephem)
        daily_df["mean_temperature"] = pandas.to_numeric(
            daily_df["mean_temperature"], errors="coerce"
        ).interpolate(limit_direction="both").fillna(0.0)
        daily_df["mean_temperature"] = daily_df["mean_temperature"].clip(lower=0.0)

        daily_df = daily_df[daily_df["date"] >= self.sowing_datetime].reset_index(drop=True)
        if daily_df.empty:
            raise ValueError(
                f"No meteorological records on or after sowing_date ({self.sowing_date_raw}) in {meteo_path}."
            )

        daily_df["thermal_time_cumul"] = daily_df["mean_temperature"].cumsum()
        daily_df["experimental_day"] = list(range(1, len(daily_df) + 1))

        if "daylength" not in daily_df.columns or daily_df["daylength"].isna().any():
            daily_df["daylength"] = self._compute_daylength_hours(
                daily_df["date"],
                latitude_deg=self.coordinates[0],
                longitude_deg=self.coordinates[1] if len(self.coordinates) > 1 else 0.0,
                elevation_m=self.coordinates[2] if len(self.coordinates) > 2 else 0.0,
            )

        if "Cut" not in daily_df.columns:
            daily_df["Cut"] = False
        else:
            daily_df["Cut"] = daily_df["Cut"].fillna(False).astype(bool)

        # Apply scheduled cutting_dates if provided
        cutting_dates = self.lsystem.cutting_dates
        if cutting_dates is not None and str(cutting_dates).strip() not in ("", "nan", "None"):
            if isinstance(cutting_dates, str):
                raw_cuts = [s for s in cutting_dates.split("x") if s.strip()]
            else:
                raw_cuts = list(cutting_dates)
            parsed_cuts = {self._parse_flexible_date(c) for c in raw_cuts}
            daily_df.loc[daily_df["date"].isin(parsed_cuts), "Cut"] = True

        # Cumulative DOY column for multi-year soil3ds runs (does not reset to 1 on Jan 1)
        doy_arr = daily_df["DOY"].to_numpy(dtype=int)
        cum_doy = [int(doy_arr[0])]
        offset = 0
        for idx in range(1, len(doy_arr)):
            if doy_arr[idx] < doy_arr[idx - 1]:
                offset += int(doy_arr[idx - 1])
            cum_doy.append(int(doy_arr[idx]) + offset)
        daily_df["DOY_soil3ds"] = cum_doy

        return daily_df

    def _load_soil3ds_parameters(self, filepath, sheetname):
        """Load ``soil3ds`` plant parameters from Excel, falling back to default ryegrass values."""
        param_dict = deepcopy(self.DEFAULT_SOIL3DS_PARAMS)
        if filepath:
            resolved = None
            try:
                resolved = self._resolve_input_file(filepath)
            except FileNotFoundError:
                if os.path.isfile(os.path.normpath(filepath)):
                    resolved = os.path.normpath(filepath)
            if resolved is not None:
                try:
                    from soil3ds.IOxls import read_plant_param

                    for candidate_sheet in (sheetname, "RGA", "graminee", "cnwheat"):
                        if not candidate_sheet:
                            continue
                        try:
                            loaded = read_plant_param(resolved, candidate_sheet)
                            if isinstance(loaded, dict):
                                param_dict = loaded
                                break
                        except Exception:
                            continue
                except ImportError:
                    pass

        param_dict["name"] = self.name
        return [deepcopy(param_dict) for _ in range(self.nb_plants)]

    def _compute_lai_proximite(self, id_plante):
        """Spatial neighborhood LAI for tillering self-regulation (supports mixed-canopy ``GAIp``)."""
        if self.GAIp is not None:
            if isinstance(self.GAIp, (list, tuple, numpy.ndarray)):
                return float(self.GAIp[id_plante])
            if isinstance(self.GAIp, dict):
                return float(self.GAIp.get(id_plante, 0.0))
            return float(self.GAIp)

        emerged_mm2 = self.lsystem.surface_foliaire_emergee
        if self.nb_plants <= 1:
            cell_mm2 = max(1.0, self.spacing_mm ** 2)
            return float(emerged_mm2[0]) / cell_mm2

        # 3x3 cell neighborhood on periodic domain (generalizing lgrass's surfol9Plantes to arbitrary coords)
        half_box_m = 1.5 * (self.spacing_mm * 1e-3)
        x0, y0, _ = self.positions[id_plante]
        if self.domain is not None:
            lx = max(1e-6, float(self.domain[1][0] - self.domain[0][0]))
            ly = max(1e-6, float(self.domain[1][1] - self.domain[0][1]))
        else:
            lx = ly = 0.0

        area_leaf_m2 = 0.0
        for q, (xq, yq, _) in enumerate(self.positions):
            dx = abs(xq - x0)
            dy = abs(yq - y0)
            if lx > 0:
                dx = min(dx, abs(lx - dx))
            if ly > 0:
                dy = min(dy, abs(ly - dy))
            if dx <= half_box_m + 1e-9 and dy <= half_box_m + 1e-9:
                area_leaf_m2 += float(emerged_mm2[q]) * 1e-6

        box_w = min(2.0 * half_box_m, lx) if lx > 0 else 2.0 * half_box_m
        box_h = min(2.0 * half_box_m, ly) if ly > 0 else 2.0 * half_box_m
        ground_m2 = max(1e-8, box_w * box_h)
        return float(area_leaf_m2 / ground_m2)

    def _initialize_lsystem_state(self):
        """Initialize L-Grass runtime globals and expand initial seedlings at exact Planter coordinates."""
        import time as _time

        random.seed(self.seed)
        numpy.random.seed(self.seed)

        lsys = self.lsystem
        nb_p = self.nb_plants

        lsys.timing = _time.time()
        lsys.TPS = 0.0
        lsys.TPS_expe = range(1000)
        lsys.meteo = self.meteo_daily
        lsys.current_day = 1
        daily_temp = float(
            self.meteo_daily.loc[self.meteo_daily["experimental_day"] == 1, "mean_temperature"].iloc[0]
        )
        lsys.daily_temperature = daily_temp
        lsys.dt_eff = self.dt * lsys.Tregul_timestep(daily_temp)
        lsys.step_cut = 0
        lsys.groupe = "croissance"
        lsys.reprise_coupe = False
        lsys.recolte_biomasse = {}

        lsys.Biomasse_aerienne = [0.0] * nb_p
        lsys.Biomasse_racinaire = [0.0] * nb_p
        lsys.BiomProd = [0.0] * nb_p
        lsys.Ray = [0.0] * nb_p
        lsys.PourcentageRootGrowthRealized = [0.0] * nb_p
        lsys.Reserve = [0.0] * nb_p
        lsys.Demande_feuille = [0.0] * nb_p
        lsys.PourcentageFeuilGrowthRealized = [1.0] * nb_p
        lsys.les_diametres = []
        lsys.Seuil = []
        lsys.Taille_finale_gaine = []
        lsys.nb_talle = []
        lsys.surface_foliaire_emergee = [0.0] * nb_p
        lsys.Surfoliaireencours = [0.0] * nb_p
        lsys.Premiecroiss = [lsys.ParamP[i]["Premiecroiss"] for i in range(nb_p)]
        lsys.Alpha = [lsys.ParamP[i]["Alpha"] for i in range(nb_p)]
        lsys.Beta = [lsys.ParamP[i]["Beta"] for i in range(nb_p)]
        lsys.t1 = [lsys.ParamP[i]["t1"] for i in range(nb_p)]
        lsys.t2 = [lsys.ParamP[i]["t2"] for i in range(nb_p)]

        lsys.df_induction = pandas.DataFrame(
            columns=[
                "Time", "Date", "Site", "Day", "Daily_mean_temperature",
                "Daily_daylength", "Id_plante", "Id_talle", "topology",
                "Leaf_produced", "Primordia_on_apex", "Spikelet_number",
                "Vernalisation_rate", "Secondary_induction_rate", "Heading_date",
            ]
        )
        lsys.df_organ_lengths = pandas.DataFrame(
            columns=["Time", "Date", "Site", "Day", "Id_plante", "Id_talle", "Id_rang", "Organ", "Length"]
        )
        lsys.tiller_appearance = pandas.DataFrame()
        lsys.radiation_interception = pandas.DataFrame()
        lsys.tiller_to_remove = pandas.DataFrame()
        lsys.les_feuilles = pandas.DataFrame(
            columns=["Plante", "id_talle", "id_rang", "Topology", "Organe", "ObjetOrgane", "Phase"]
        )

        # Open raw CSV streams in <out_folder>/<name>/brut (or devnull when out_folder is None)
        lsys.outvarfile = "surface_biomass.csv"
        lsys.outvarfile2 = "sorties_feuilles_finales.csv"
        if self.brut_folder:
            f1_path = os.path.join(self.brut_folder, lsys.outvarfile)
            f2_path = os.path.join(self.brut_folder, lsys.outvarfile2)
        else:
            f1_path = os.devnull
            f2_path = os.devnull

        lsys.chemin_fichier1 = open(f1_path, "w", newline="")
        lsys.surface_biomass = csv.writer(lsys.chemin_fichier1)
        lsys.surface_biomass.writerow([
            "TPS", "Espacement", "Densite", "id plante", "id talle", "topology",
            "nb_feuille_emergees", "Biomasse_feuilles_emergees", "Surface_feuilles_emergees",
        ])

        lsys.chemin_fichier2 = open(f2_path, "w", newline="")
        lsys.taille_finale_feuille = csv.writer(lsys.chemin_fichier2)
        lsys.taille_finale_feuille.writerow([
            "TPS", "Espacement", "Densite", "id plante", "talle", "rang",
            "Phase", "taille feuille", "taille gaine", "taille limbe",
        ])

        # Override LAI_proximite & neutralize Start() so step-by-step derive() preserves custom state
        lsys.LAI_proximite = self._compute_lai_proximite
        lsys.Start = lambda *args, **kwargs: None

        # Expand CouvertVegetal(1) -> Plante(True) -> initial organs with dt = 0 so TPS remains 0.0
        self.lstring = lsys.axiom
        saved_cut_day1 = bool(lsys.meteo.loc[lsys.meteo["experimental_day"] == 1, "Cut"].iloc[0])
        lsys.meteo.loc[lsys.meteo["experimental_day"] == 1, "Cut"] = False
        lsys.dt = 0.0

        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=FutureWarning)
            # Step A: CouvertVegetal(1) -> CouvertVegetal(2) + nb_plants MoveTo(...) Plante(param, True)
            self.lstring = lsys.derive(self.lstring, 0, 1)

            # Inject exact Planter 3D coordinates (converted from m to mm) and plant azimuths
            rng = random.Random(self.seed)
            plant_cursor = 0
            roll_cursor = 0
            for mod in self.lstring:
                if mod.name == "RollR" and roll_cursor < nb_p:
                    if self.random_azimuth:
                        mod[0] = float(rng.uniform(0.0, 360.0))
                    roll_cursor += 1
                elif mod.name == "MoveTo" and plant_cursor < nb_p:
                    px, py, pz = self.positions[plant_cursor]
                    mod[0] = float(px * 1000.0)
                    mod[1] = float(py * 1000.0)
                    mod[2] = float(pz * 1000.0)
                    plant_cursor += 1

            # Step B: Plante(param, True) -> initial phytomere, Feuille, Entrenoeud, ApexTal, apex
            self.lstring = lsys.derive(self.lstring, 1, 1)

        lsys.dt = self.dt
        lsys.TPS = 0.0
        lsys.current_day = 1
        lsys.meteo.loc[lsys.meteo["experimental_day"] == 1, "Cut"] = saved_cut_day1
        self._derivation_counter = 2

    # -------------------------------------------------------------------------
    # Core PlantFusion Coupling API (Lighting, Soil, Stepping, Output)
    # -------------------------------------------------------------------------

    def light_inputs(self, planter=None, elements="triangles"):
        """Return the above-ground 3D PlantGL scene of L-Grass plants scaled to meters.

        Parameters
        ----------
        planter : Planter, optional
            Accepted for call-signature compatibility with ``Wheat_wrapper.light_inputs(planter)``.
        elements : str, optional
            Scene representation type (``"triangles"``), by default ``"triangles"``.

        Returns
        -------
        openalea.plantgl.all.Scene
            3D PlantGL scene in meters where each shape ``id`` matches its module index in ``self.lstring``.
        """
        if elements != "triangles":
            raise ValueError(f"L_grass_wrapper only supports elements='triangles' (got '{elements}').")

        raw_scene = self.lsystem.sceneInterpretation(self.lstring)
        scene_m = pgl.Scene()
        if raw_scene is None:
            return scene_m

        scale_vec = pgl.Vector3(0.001, 0.001, 0.001)  # mm -> m
        lstr_len = len(self.lstring)

        for shp in raw_scene:
            organ_id = int(shp.id)
            if self.caribu_scene and 0 <= organ_id < lstr_len:
                mod_name = self.lstring[organ_id].name
                if mod_name in self.ROOT_AND_HELPER_MODULES:
                    continue
            scaled_geom = pgl.Scaled(scale_vec, shp.geometry)
            scene_m.add(pgl.Shape(scaled_geom, shp.appearance, shp.id))

        return scene_m

    def light_results(
        self,
        energy,
        lighting,
        selective_global_index=None,
        energy_unit="micromol.m-2.s-1",
        daily=False,
    ) -> None:
        """Interpret lighting outputs from ``Light_wrapper`` for L-Grass plants.

        Parameters
        ----------
        energy : float
            Incident PAR radiation. By default interpreted in ``micromol.m-2.s-1`` (matching
            ``Wheat_wrapper.energy(t)``) when ``daily=False``, or in ``W.m-2`` when
            ``energy_unit="W.m-2"`` / ``daily=True`` (matching ``L_egume_wrapper.energy()``).
        lighting : Light_wrapper
            Executed ``Light_wrapper`` instance providing ``results_organs()`` and ``soil_energy()``.
        selective_global_index : int, optional
            Override ``self.global_index`` when matching ``VegetationType``, by default ``None``.
        energy_unit : str, optional
            ``"micromol.m-2.s-1"`` or ``"W.m-2"``, by default ``"micromol.m-2.s-1"``.
        daily : bool, optional
            Set ``True`` in daily-step loops where ``energy`` is daily mean PAR in ``W.m-2``
            (such as ``lgrass.energy()``), by default ``False``.
        """
        target_index = self.global_index if selective_global_index is None else selective_global_index

        results = lighting.results_organs()
        lightmodel = lighting.lightmodel

        plant_ei_area = [0.0] * self.nb_plants
        plant_eabs_area = [0.0] * self.nb_plants
        tiller_ei_num = {}
        tiller_area_den = {}
        total_canopy_ei_area = 0.0

        if results is not None and not results.empty:
            if lightmodel == "caribu":
                total_canopy_ei_area = float((results["par Ei"] * results["Area"]).sum())
            elif lightmodel == "ratp":
                total_canopy_ei_area = float(results["Intercepted"].sum())

            df_esp = results[results["VegetationType"] == target_index]
            lstr_len = len(self.lstring)

            for _, row in df_esp.iterrows():
                organ_id = int(row["Organ"])
                if not (0 <= organ_id < lstr_len):
                    continue
                mod = self.lstring[organ_id]
                if len(mod) == 0 or not hasattr(mod[0], "id_plante"):
                    continue

                p_id = int(mod[0].id_plante)
                if not (0 <= p_id < self.nb_plants):
                    continue

                area_m2 = float(row["Area"]) if "Area" in row else 0.0
                if lightmodel == "caribu":
                    ei_rel = float(row["par Ei"])
                    eabs_rel = float(row["par Eabs"])
                    ei_area = ei_rel * area_m2
                    eabs_area = eabs_rel * area_m2
                elif lightmodel == "ratp":
                    ei_area = float(row["Intercepted"])
                    eabs_area = float(row["PARa"])
                    ei_rel = ei_area / max(area_m2, 1e-12)
                else:
                    ei_rel = 0.0
                    ei_area = 0.0
                    eabs_area = 0.0

                plant_ei_area[p_id] += ei_area
                plant_eabs_area[p_id] += eabs_area

                if hasattr(mod[0], "id_talle"):
                    key = (p_id, int(mod[0].id_talle))
                    tiller_ei_num[key] = tiller_ei_num.get(key, 0.0) + ei_rel * area_m2
                    tiller_area_den[key] = tiller_area_den.get(key, 0.0) + area_m2

        self.plant_ei_area = plant_ei_area
        self.plant_eabs_area = plant_eabs_area
        self.tiller_ei = {
            k: tiller_ei_num[k] / max(tiller_area_den[k], 1e-12) for k in tiller_ei_num
        }

        # Update per-plant relative canopy interception epsi [0-1] for soil3ds transpiration split
        soil_qi = lighting.soil_energy()
        if soil_qi >= 0.0:
            pari_soil = max(1.0 - float(soil_qi), 1e-15)
        else:
            pari_soil = min(1.0, sum(plant_ei_area) / max(self.domain_area, 1e-12))

        if total_canopy_ei_area > 0.0:
            self.epsi = [
                float(pari_soil * (plant_ei_area[p] / (total_canopy_ei_area + 1e-15)))
                for p in range(self.nb_plants)
            ]
        else:
            self.epsi = [0.0] * self.nb_plants

        # Convert incident PAR flux to W.m-2 and update step assimilate supply
        unit = "W.m-2" if daily and energy_unit == "micromol.m-2.s-1" else energy_unit
        flux_w_m2 = self._to_par_watts_m2(float(energy), unit)

        if daily:
            # Spread daily PAR evenly across the 24 hourly sub-steps
            for p in range(self.nb_plants):
                hourly_mj = plant_eabs_area[p] * flux_w_m2 * (self.dt * self.HOUR_TO_SECOND) * 1e-6
                self._ray_24h_buffers[p] = deque(
                    [hourly_mj] * self._steps_per_day, maxlen=self._steps_per_day
                )
            self._apply_hourly_assimilate_supply(push_new_sample=False, flux_w_m2=flux_w_m2)
        else:
            self._apply_hourly_assimilate_supply(push_new_sample=True, flux_w_m2=flux_w_m2)

        if self.option_tiller_regression:
            self._update_tiller_regression_targets(flux_w_m2)

        self._light_updated_this_step = True

    def _to_par_watts_m2(self, energy_val, energy_unit):
        """Convert incident PAR value to ``W . m^-2``."""
        if energy_unit in ("micromol.m-2.s-1", "umol.m-2.s-1", "PPFD"):
            return max(0.0, energy_val / self.PAR_MICROMOL_PER_JOULE)
        if energy_unit in ("W.m-2", "RG"):
            return max(0.0, energy_val)
        raise ValueError(
            f"Unsupported energy_unit '{energy_unit}'. Choose 'micromol.m-2.s-1' or 'W.m-2'."
        )

    def _apply_hourly_assimilate_supply(self, push_new_sample=True, flux_w_m2=0.0):
        """Update ``lsystem.Ray`` and ``lsystem.BiomProd`` from a 24h rolling assimilate buffer."""
        for p in range(self.nb_plants):
            step_mj = self.plant_eabs_area[p] * flux_w_m2 * (self.dt * self.HOUR_TO_SECOND) * 1e-6
            self.last_step_par_mj[p] = step_mj
            self.daily_par_mj[p] += step_mj
            if push_new_sample:
                self._ray_24h_buffers[p].append(step_mj)

            mean_hourly_mj = float(sum(self._ray_24h_buffers[p])) / len(self._ray_24h_buffers[p])
            stress_mult = self.water_stress_factor[p] * self.N_stress_factor[p]
            biom_prod = mean_hourly_mj * self.RUE * stress_mult

            # Seed reserve floor before first leaf emerges above sheath so emerging seedlings do not stall
            if self.option_morphogenetic_regulation_by_carbon:
                biom_aer = float(self.lsystem.Biomasse_aerienne[p])
                t1_p = float(self.lsystem.t1[p])
                t2_p = float(self.lsystem.t2[p])
                if biom_aer < t1_p:
                    seed_supply = t2_p * t1_p * (1.0 - biom_aer / max(t1_p, 1e-12))
                    biom_prod = max(biom_prod, seed_supply)

            self.lsystem.Ray[p] = mean_hourly_mj
            self.lsystem.BiomProd[p] = biom_prod

    def _update_tiller_regression_targets(self, flux_w_m2):
        """Populate ``lsystem.tiller_to_remove`` for shaded dependent tillers (<= 4 leaves)."""
        df_ind = self.lsystem.df_induction
        if df_ind.empty or not self.tiller_ei:
            return
        latest_day = df_ind["Day"].max()
        sub = df_ind[df_ind["Day"] == latest_day]
        rows_to_remove = []
        daily_par_factor = flux_w_m2 * 86400.0 * 1e-6  # MJ.m-2.d-1 equivalent
        for _, r in sub[sub["Leaf_produced"] <= 4].iterrows():
            p_id = int(r["Id_plante"])
            t_id = int(r["Id_talle"])
            if t_id == 0:
                continue
            ei_mj = self.tiller_ei.get((p_id, t_id), 1.0) * max(daily_par_factor, 1.0)
            if ei_mj < float(self.lsystem.ParamP[p_id].get("PS_compensation_point", 0.0)):
                rows_to_remove.append({"id_plante": p_id, "id_talle": t_id})
        self.lsystem.tiller_to_remove = pandas.DataFrame(rows_to_remove)

    def soil_inputs(self, soil=None, planter=None, lighting=None):
        """Compute the 4-tuple of ``soil3ds`` inputs for all plants in this L-Grass instance.

        Parameters
        ----------
        soil : Soil_wrapper, optional
            ``Soil_wrapper`` instance providing voxel grid dimensions and ``whichvoxel_xy``.
            Cached after the first call so ``soil_inputs()`` with no arguments also works.
        planter : Planter, optional
            Optional ``Planter`` override, by default ``self.planter``.
        lighting : Light_wrapper, optional
            If provided and ``self.epsi`` has not been updated yet, refreshes ``epsi``.

        Returns
        -------
        tuple
            ``(N_content_roots_per_plant, roots_length_per_plant_per_soil_layer,
            plants_soil_parameters, plants_light_interception)``
        """
        if soil is not None:
            self._last_soil_wrapper = soil
        soil_w = self._last_soil_wrapper
        if soil_w is None:
            raise ValueError(
                f"L_grass_wrapper ({self.name}): 'soil' (Soil_wrapper) must be passed to soil_inputs()."
            )

        # Auto-update rooting depth if user hasn't set it manually
        max_soil_depth = float(sum(soil_w.soil.dxyz[2]))
        if self._auto_root_depth:
            self.rooting_depth = min(
                self.min_root_depth + self.days_elapsed * self.root_explo_rate,
                max_soil_depth,
            )
        else:
            self.rooting_depth = min(float(self.rooting_depth), max_soil_depth)
        layer_dz = float(soil_w.soil.dxyz[2][0])
        self.roots_bound = max(1, min(math.ceil(self.rooting_depth / layer_dz), len(soil_w.soil.dxyz[2])))

        # Refresh epsi from lighting if requested and currently zero
        if lighting is not None and sum(self.epsi) == 0.0:
            results = lighting.results_organs()
            if results is not None and not results.empty:
                df_esp = results[results["VegetationType"] == self.global_index]
                total_area = float(results["Area"].sum()) if "Area" in results else 0.0
                esp_area = float(df_esp["Area"].sum()) if "Area" in df_esp else 0.0
                soil_qi = lighting.soil_energy()
                pari_soil = max(1.0 - float(soil_qi), 1e-15) if soil_qi >= 0 else 0.0
                share = pari_soil * (esp_area / max(total_area, 1e-15)) / self.nb_plants
                self.epsi = [share] * self.nb_plants

        ls_roots = self.compute_roots_length(soil_w)
        ls_N = list(self.N_content_roots)
        ls_epsi = list(self.epsi)

        return (
            ls_N,
            ls_roots,
            self.soil_parameters,
            ls_epsi,
        )

    def compute_roots_length(self, soil_wrapper, epsilon=1e-10):
        """Distribute per-plant root lengths (in m) across ``soil3ds`` voxels ``[nz, nx, ny]``."""
        nz, nx, ny = soil_wrapper.soil_dimensions
        ls_roots = []

        # Optional direct 3D voxelization when 3D ArchiSimple root modules exist in lstring
        if self.rootdistribtype in ("3d", "archisimple") and self.lsystem.OptionRacine != "SansRacines":
            per_plant_grids = [numpy.full((nz, nx, ny), epsilon, dtype=float) for _ in range(self.nb_plants)]
            current_plant = 0
            z_edges_m = numpy.cumsum(soil_wrapper.soil.dxyz[2])
            lx = float(sum(soil_wrapper.soil.dxyz[0]))
            ly = float(sum(soil_wrapper.soil.dxyz[1]))
            x_orig, y_orig = float(soil_wrapper.soil.origin[0]), float(soil_wrapper.soil.origin[1])

            for mod in self.lstring:
                if mod.name == "Plante":
                    current_plant = int(mod[0].id_plante)
                elif mod.name == "tip" and 0 <= current_plant < self.nb_plants:
                    tip_obj = mod[0]
                    seg_len_m = max(0.0, float(tip_obj.longueur) * 1e-3)
                    if seg_len_m > 0:
                        px, py, _ = self.positions[current_plant]
                        wx = x_orig + ((px + float(tip_obj.posO[0]) * 1e-3 - x_orig) % max(lx, 1e-6))
                        wy = y_orig + ((py + float(tip_obj.posO[1]) * 1e-3 - y_orig) % max(ly, 1e-6))
                        depth_m = max(0.0, -float(tip_obj.posO[2]) * 1e-3)
                        ix, iy = soil_wrapper.whichvoxel_xy((wx, wy, 0.0))
                        ix = min(max(0, ix), nx - 1)
                        iy = min(max(0, iy), ny - 1)
                        iz = min(int(numpy.searchsorted(z_edges_m, depth_m)), nz - 1)
                        per_plant_grids[current_plant][iz, ix, iy] += seg_len_m
            return per_plant_grids

        # Biomass-based root length distribution (matching Wheat_wrapper options)
        for p_id, pos in enumerate(self.positions):
            root_mass_g = max(0.0, float(self.lsystem.Biomasse_racinaire[p_id]))
            ix, iy = soil_wrapper.whichvoxel_xy(pos)
            ix = min(max(0, ix), nx - 1)
            iy = min(max(0, iy), ny - 1)
            grid = self.rootsdistribution(
                roots_mass=root_mass_g,
                ix=ix,
                iy=iy,
                soil_wrapper=soil_wrapper,
                rootdistribtype=self.rootdistribtype,
                epsilon=epsilon,
            )
            ls_roots.append(grid)

        return ls_roots

    def rootsdistribution(
        self, roots_mass, ix, iy, soil_wrapper, rootdistribtype="profile", epsilon=1e-10
    ):
        """Distribute one plant's root length ``roots_mass * SRL`` across ``soil3ds`` voxels."""
        nz, nx, ny = soil_wrapper.soil_dimensions
        roots_length_per_voxel = numpy.full((nz, nx, ny), epsilon, dtype=float)
        total_length_m = float(roots_mass) * self.SRL
        if total_length_m <= 0.0:
            return roots_length_per_voxel

        if rootdistribtype == "homogeneous":
            roots_length_per_voxel[:, :, :] += total_length_m / (nz * nx * ny)

        elif rootdistribtype == "column":
            n_active = max(1, min(self.roots_bound, nz))
            roots_length_per_voxel[:n_active, ix, iy] += total_length_m / n_active

        elif rootdistribtype == "bound":
            n_active = max(1, min(self.roots_bound, nz))
            roots_length_per_voxel[:n_active, :, :] += total_length_m / (n_active * nx * ny)

        elif rootdistribtype == "profile":
            layer_cm = float(soil_wrapper.soil.dxyz[2][0]) * 100.0
            depth_cm = max(layer_cm * 0.5, float(self.rooting_depth) * 100.0)
            prof_df = self.get_mass_repartition(
                layer_thickness=layer_cm, front_depth=depth_cm, total_mass=roots_mass
            )
            if not prof_df.empty:
                masses = prof_df["mass"].to_numpy(dtype=float)
                n_layers = min(len(masses), nz)
                for iz in range(n_layers):
                    roots_length_per_voxel[iz, :, :] += (masses[iz] * self.SRL) / (nx * ny)
                if len(masses) > nz:
                    overflow = float(numpy.sum(masses[nz:])) * self.SRL
                    roots_length_per_voxel[nz - 1, :, :] += overflow / (nx * ny)
            else:
                roots_length_per_voxel[0, :, :] += total_length_m / (nx * ny)
        else:
            raise ValueError(
                f"Unknown rootdistribtype '{rootdistribtype}'. "
                f"Choose among 'profile', 'homogeneous', 'column', 'bound', '3d'."
            )

        return roots_length_per_voxel

    @staticmethod
    def get_mass_repartition(layer_thickness, front_depth, total_mass, k=0.002, p=0.05, resolution=0.1):
        """STICS-like vertical root mass profile across soil layers (depths in cm, mass in g)."""
        front_depth = -abs(float(front_depth))
        layer_thickness = abs(float(layer_thickness))
        if total_mass <= 0.0 or front_depth == 0.0:
            return pandas.DataFrame()

        profile = numpy.arange(0.0, front_depth - 1e-9, -resolution)
        if len(profile) < 2:
            return pandas.DataFrame({"mass": [total_mass]})

        dis_values = p + (1.0 - p) * numpy.exp(-k * (profile ** 2))
        raw_masses = dis_values[:-1] - dis_values[1:]
        total_raw = float(numpy.sum(raw_masses))
        if total_raw <= 0.0:
            return pandas.DataFrame()

        final_masses = raw_masses * (total_mass / total_raw)
        layer_top_edges = numpy.arange(0.0, front_depth, -layer_thickness)
        layer_bottom_edges = layer_top_edges - layer_thickness

        layer_masses = []
        for top, bottom in zip(layer_top_edges, layer_bottom_edges):
            mask = (profile[:-1] >= bottom) & (profile[:-1] < top)
            layer_masses.append(float(numpy.sum(final_masses[mask])))

        return pandas.DataFrame({
            "layer_top": layer_top_edges,
            "layer_bottom": layer_bottom_edges,
            "layer_center": 0.5 * (layer_top_edges + layer_bottom_edges),
            "mass": layer_masses,
        })

    def soil_results(self, results_soil, planter=None, selective_global_index=None) -> None:
        """Ingest ``Soil_wrapper`` outputs (accepts either full ``soil.results`` or ``soil.results[4]``).

        Parameters
        ----------
        results_soil : list
            Either the 6-element ``soil.results`` list ``[soil, stateEV, ls_ftsw, ls_transp,
            ls_Act_Nuptake_plt, temps_sol]`` (like ``L_egume_wrapper.soil_results``) or
            ``soil.results[4]`` (``ls_Act_Nuptake_plt``, like ``Wheat_wrapper.soil_results``).
        planter : Planter, optional
            Planter providing global plant indexing across species, by default ``self.planter``.
        selective_global_index : int, optional
            Override ``self.global_index`` when slicing plant arrays, by default ``None``.
        """
        pl = planter if planter is not None else self.planter
        g_idx = self.global_index if selective_global_index is None else selective_global_index

        if pl is not None and g_idx < len(pl.number_of_plants):
            idx_start = sum(pl.number_of_plants[:g_idx])
            idx_end = sum(pl.number_of_plants[: g_idx + 1])
        else:
            idx_start, idx_end = 0, self.nb_plants

        is_full_tuple = (
            isinstance(results_soil, (list, tuple))
            and len(results_soil) == 6
            and hasattr(results_soil[0], "dxyz")
        )

        raw_nupt_list = results_soil[4] if is_full_tuple else results_soil
        if len(raw_nupt_list) == self.nb_plants and idx_end > len(raw_nupt_list):
            idx_start, idx_end = 0, self.nb_plants

        if is_full_tuple:
            soil_obj, state_ev, ls_ftsw, ls_transp, ls_act_nupt, temps_sol = results_soil
            self.ftsw = [float(x) for x in ls_ftsw[idx_start:idx_end]]
            self.transp = [float(x) for x in ls_transp[idx_start:idx_end]]
            uptake_slice = ls_act_nupt[idx_start:idx_end]
            temps_slice = temps_sol[idx_start:idx_end]
            self.results_soil = [soil_obj, state_ev, self.ftsw, self.transp, uptake_slice, temps_slice]
        else:
            uptake_slice = results_soil[idx_start:idx_end]

        for p in range(min(self.nb_plants, len(uptake_slice))):
            # In soil3ds, Act_Nuptake_plt[p] is a 3D voxel array of daily N uptake in kg N / plant
            nupt_kg = float(numpy.sum(uptake_slice[p]))
            self.act_Nuptake_plt[p] = nupt_kg

            total_dm_g = float(self.lsystem.Biomasse_aerienne[p] + self.lsystem.Biomasse_racinaire[p])
            if not self._plant_N_initialized[p] and total_dm_g > 0.0:
                self.plant_N_g[p] = total_dm_g * (self.N_content_roots[p] / 100.0)
                self._plant_N_initialized[p] = True

            self.plant_N_g[p] += max(0.0, nupt_kg * 1000.0)  # kg N -> g N
            if total_dm_g > 1e-6:
                pct_n = (self.plant_N_g[p] / total_dm_g) * 100.0
                self.N_content_roots[p] = float(numpy.clip(pct_n, 0.3, 4.5))

            if self.option_water_stress:
                tresh_exp = float(self.soil_parameters[p].get("WaterTreshExp", 0.4))
                ftsw_p = self.ftsw[p] if p < len(self.ftsw) else 1.0
                self.water_stress_factor[p] = float(numpy.clip(ftsw_p / max(tresh_exp, 1e-6), 0.05, 1.0))

            if self.option_N_stress:
                n_min = float(self.soil_parameters[p].get("treshminN", 0.8))
                n_max = float(self.soil_parameters[p].get("treshmaxN", 2.2))
                n_rel = (self.N_content_roots[p] - n_min) / max(n_max - n_min, 1e-6)
                self.N_stress_factor[p] = float(numpy.clip(n_rel, 0.1, 1.0))

    def _step_one_hour(self):
        """Advance L-Grass by one hourly growth step, completing any 4-step cut micro-cycle inline."""
        max_day = int(self.meteo_daily["experimental_day"].max())
        if int(self.lsystem.current_day) > max_day:
            raise IndexError(
                f"L_grass_wrapper ({self.name}): simulation exceeded available meteo days ({max_day})."
            )

        prev_day = int(self.lsystem.current_day)

        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=FutureWarning)
            self.lstring = self.lsystem.derive(self.lstring, self._derivation_counter, 1)
            self._derivation_counter += 1

            # When a cut triggers, lgrass enters groupe == 'defoliation' for 4 auxiliary derivations
            # without advancing TPS. Run those auxiliary derivations immediately so geometry is valid
            # and TPS advances by exact dt (1 hour), preventing any clock drift with CN-Wheat/Soil3DS.
            safety = 0
            while self.lsystem.groupe == "defoliation" and safety < 8:
                self.lstring = self.lsystem.derive(self.lstring, self._derivation_counter, 1)
                self._derivation_counter += 1
                safety += 1

        new_day = int(self.lsystem.current_day)
        if new_day > prev_day:
            self._record_daily_snapshot(completed_day=prev_day)
            self.days_elapsed += 1
            self.daily_par_mj = [0.0] * self.nb_plants

    def derive(self, t=None, steps=1):
        """Advance the L-Grass L-system by ``steps`` hourly derivations.

        Parameters
        ----------
        t : int, optional
            Optional simulation step index (for compatibility with ``L_egume_wrapper.derive(t)``).
        steps : int, optional
            Number of hourly derivations to run, by default ``1``.
        """
        for _ in range(int(steps)):
            self._step_one_hour()

    def run(self, t_light=None, steps=1):
        """Run one (or ``steps``) hourly timestep(s) of L-Grass.

        Mirrors ``Wheat_wrapper.run(t_wheat)`` when ``steps=1``: on intermediate hours where
        ``light_results()`` was not just called, scales absorbed PAR using cached organ ``Erel``
        (``self.plant_eabs_area``) and ``self.energy(t_light)``.

        Parameters
        ----------
        t_light : int, optional
            Hourly index into ``self.meteo`` (when an hourly meteo CSV is loaded), by default ``None``.
        steps : int, optional
            Number of hourly steps to execute, by default ``1``.
        """
        for step_offset in range(int(steps)):
            if not self._light_updated_this_step:
                if t_light is not None and self.meteo is not None and (t_light + step_offset) in self.meteo.index:
                    pari_umol = float(self.energy(t_light + step_offset))
                    flux_w = self._to_par_watts_m2(pari_umol, "micromol.m-2.s-1")
                    self._apply_hourly_assimilate_supply(push_new_sample=True, flux_w_m2=flux_w)
                elif self.meteo is None:
                    flux_w = float(self.energy())
                    self._apply_hourly_assimilate_supply(push_new_sample=True, flux_w_m2=flux_w)

            self._step_one_hour()
            self._light_updated_this_step = False

    def run_day(self):
        """Advance L-Grass by one full 24-hour day (convenience method for daily coupling loops)."""
        self.run(t_light=None, steps=self._steps_per_day)

    def _record_daily_snapshot(self, completed_day):
        """Store daily plant and canopy state for postprocessing CSVs and plots."""
        row_met = self.meteo_daily[self.meteo_daily["experimental_day"] == completed_day]
        if not row_met.empty:
            date_str = row_met["date"].iloc[0].strftime("%Y-%m-%d")
            doy_val = int(row_met["DOY"].iloc[0])
        else:
            date_str = ""
            doy_val = completed_day

        les_f = self.lsystem.les_feuilles
        for p in range(self.nb_plants):
            if not les_f.empty:
                sub_p = les_f[les_f["Plante"] == p]
                nb_tillers = int(sub_p["id_talle"].nunique())
                nb_emerged = int((sub_p["Phase"] != "cachee").sum())
            else:
                nb_tillers = 1
                nb_emerged = 0

            leaf_area_m2 = float(self.lsystem.surface_foliaire_emergee[p]) * 1e-6
            self.daily_history.append({
                "TPS": float(self.lsystem.TPS),
                "Day": int(completed_day),
                "DOY": doy_val,
                "Date": date_str,
                "plant_id": p + 1,
                "shoot_biomass_g": float(self.lsystem.Biomasse_aerienne[p]),
                "root_biomass_g": float(self.lsystem.Biomasse_racinaire[p]),
                "emerged_leaf_area_m2": leaf_area_m2,
                "nb_tillers": nb_tillers,
                "nb_emerged_leaves": nb_emerged,
                "PARa_MJ": float(self.daily_par_mj[p]),
                "epsi": float(self.epsi[p]),
                "FTSW": float(self.ftsw[p]) if p < len(self.ftsw) else numpy.nan,
                "Nuptake_kg": float(self.act_Nuptake_plt[p]),
                "N_content_roots_pct": float(self.N_content_roots[p]),
            })

    def end(self, run_postprocessing=False, run_graphs=False):
        """Write L-Grass raw outputs, optional postprocessing summaries/graphs, and close files.

        Parameters
        ----------
        run_postprocessing : bool, optional
            Write daily plant & canopy summary CSV files in ``<out_folder>/<name>/postprocessing``,
            by default ``False``.
        run_graphs : bool, optional
            Generate L-Grass & canopy evolution plots in ``<out_folder>/<name>/graphs``,
            by default ``False``.
        """
        if self._closed:
            return
        self._closed = True

        lsys = self.lsystem

        # Write final mature leaves and close open file handles
        try:
            les_f = lsys.les_feuilles
            if not les_f.empty:
                for p in range(self.nb_plants):
                    mature_leaves = les_f[
                        (les_f["Plante"] == p) & (les_f["Phase"] == "mature")
                    ]["ObjetOrgane"].tolist()
                    for x in mature_leaves:
                        lsys.taille_finale_feuille.writerow([
                            lsys.TPS, lsys.Espacement, lsys.Densite, p + 1,
                            x.id_talle + 1, x.id_rang + 1, x.Phase,
                            x.Taillefeuille, x.Taillegaine, x.Taillelimbe,
                        ])
        finally:
            for handle_attr in ("chemin_fichier1", "chemin_fichier2"):
                fh = getattr(lsys, handle_attr, None)
                if fh is not None and not fh.closed:
                    fh.close()

        if self.brut_folder:
            ind_path = os.path.join(self.brut_folder, f"{lsys.output_induction_file_name}.csv")
            org_path = os.path.join(self.brut_folder, f"{lsys.output_organ_lengths_file_name}.csv")
            rec_path = os.path.join(self.brut_folder, "recolte_biomasse.csv")

            lsys.df_induction.to_csv(ind_path, index=False)
            lsys.df_organ_lengths.to_csv(org_path, index=False)

            with open(rec_path, "w", newline="") as csv_file:
                writer = csv.writer(csv_file)
                writer.writerow(["Day", "Biomass (g)"])
                for day_key, val in lsys.recolte_biomasse.items():
                    writer.writerow([day_key, val])

        df_daily = pandas.DataFrame(self.daily_history)
        if self.postpro_folder and (run_postprocessing or not df_daily.empty):
            if not df_daily.empty:
                save_df_to_csv(
                    df_daily,
                    os.path.join(self.postpro_folder, "plants_daily_outputs.csv"),
                    precision=6,
                )
                canopy_df = (
                    df_daily.groupby(["Day", "DOY", "Date"], as_index=False)
                    .agg(
                        TPS=("TPS", "max"),
                        shoot_biomass_g_m2=("shoot_biomass_g", lambda s: float(s.sum()) / self.domain_area),
                        root_biomass_g_m2=("root_biomass_g", lambda s: float(s.sum()) / self.domain_area),
                        LAI=("emerged_leaf_area_m2", lambda s: float(s.sum()) / self.domain_area),
                        mean_tillers_per_plant=("nb_tillers", "mean"),
                        PARa_MJ_m2=("PARa_MJ", lambda s: float(s.sum()) / self.domain_area),
                        epsi_canopy=("epsi", "sum"),
                        mean_FTSW=("FTSW", "mean"),
                        Nuptake_kg_ha=("Nuptake_kg", lambda s: float(s.sum()) / self.domain_area * 10000.0),
                    )
                )
                save_df_to_csv(
                    canopy_df,
                    os.path.join(self.postpro_folder, "canopy_daily_outputs.csv"),
                    precision=6,
                )

        if run_graphs and self.graphs_folder:
            self._generate_graphs(df_daily)

        print(f"{self.name} (L-Grass) - done")
        lsys.clear()

    def _generate_graphs(self, df_daily):
        """Generate native L-Grass plots and canopy summary plots."""
        plt.ioff()
        # Native L-Grass plots when raw CSVs are non-empty
        if self.brut_folder:
            try:
                from lgrass import Lgrass_plot_functions

                graphic = Lgrass_plot_functions.GraphicOutputs(self.graphs_folder)
                sb_path = os.path.join(self.brut_folder, self.lsystem.outvarfile)
                if os.path.isfile(sb_path) and os.path.getsize(sb_path) > 100:
                    df_sb = pandas.read_csv(sb_path)
                    if not df_sb.empty:
                        graphic.graph_tiller_number(sb_path)
                        graphic.graph_LAI(sb_path, self.lsystem.Espacement)
                if not self.lsystem.df_induction.empty and self.lsystem.option_floraison:
                    graphic.graph_induction(
                        os.path.join(self.brut_folder, self.lsystem.output_induction_file_name)
                    )
            except Exception as exc:
                warnings.warn(f"L_grass_wrapper ({self.name}): native plot generation skipped ({exc})")

        # Canopy time-series summary plot
        if not df_daily.empty:
            canopy = df_daily.groupby("Day", as_index=False).agg(
                LAI=("emerged_leaf_area_m2", lambda s: float(s.sum()) / self.domain_area),
                shoot_g_m2=("shoot_biomass_g", lambda s: float(s.sum()) / self.domain_area),
                root_g_m2=("root_biomass_g", lambda s: float(s.sum()) / self.domain_area),
                tillers=("nb_tillers", "mean"),
            )
            fig, axs = plt.subplots(3, 1, figsize=(8, 10), sharex=True)
            axs[0].plot(canopy["Day"], canopy["LAI"], color="#2ca02c", linewidth=2)
            axs[0].set_ylabel("LAI (m²/m²)")
            axs[0].set_title(f"{self.name} — Canopy Evolution")
            axs[0].grid(True, linestyle=":", alpha=0.7)

            axs[1].plot(canopy["Day"], canopy["shoot_g_m2"], label="Shoot", color="#1f77b4", linewidth=2)
            axs[1].plot(canopy["Day"], canopy["root_g_m2"], label="Roots", color="#8c564b", linewidth=2)
            axs[1].set_ylabel("Dry Mass (g/m²)")
            axs[1].legend()
            axs[1].grid(True, linestyle=":", alpha=0.7)

            axs[2].plot(canopy["Day"], canopy["tillers"], color="#ff7f0e", linewidth=2)
            axs[2].set_ylabel("Mean Tillers / Plant")
            axs[2].set_xlabel("Days since sowing")
            axs[2].grid(True, linestyle=":", alpha=0.7)

            fig.tight_layout()
            fig.savefig(os.path.join(self.graphs_folder, "canopy_summary.png"), dpi=150)
            plt.close(fig)

    # -------------------------------------------------------------------------
    # Management & Timekeeper Utility Methods (compatible with Wheat & L-egume)
    # -------------------------------------------------------------------------

    def schedule_a_cut(self, hcut=5.0, cut_day=None):
        """Schedule a defoliation cut at height ``hcut`` (in cm, matching ``L_egume_wrapper``).

        Parameters
        ----------
        hcut : float, optional
            Cutting height in **cm** (converted internally to ``mm`` for L-Grass ``HCOUP``),
            by default ``5.0``.
        cut_day : int, optional
            ``experimental_day`` on which to trigger the cut. Defaults to ``current_day + 1``
            (or ``current_day`` if not yet cut today).
        """
        hcoup_mm = float(hcut) * 10.0
        for p_dict in self.lsystem.ParamP:
            p_dict["HCOUP"] = hcoup_mm

        target_day = int(self.lsystem.current_day) + 1 if cut_day is None else int(cut_day)
        self.lsystem.meteo.loc[self.lsystem.meteo["experimental_day"] == target_day, "Cut"] = True

    def get_canopy_height(self, percentage=10):
        """Return the average height (in cm, matching ``L_egume_wrapper``) of the top X% shapes."""
        from plantfusion.utils import get_top_height

        scene_m = self.light_inputs()
        return float(get_top_height(scene_m, percentage=percentage) * 100.0)

    def set_rooting_depth(self, depth_m, soil_wrapper=None):
        """Manually set root front depth in meters (disables automatic daily root depth progression)."""
        self._auto_root_depth = False
        self.rooting_depth = float(depth_m)
        if soil_wrapper is not None:
            dz = float(soil_wrapper.soil.dxyz[2][0])
            self.roots_bound = max(
                1, min(math.ceil(self.rooting_depth / dz), len(soil_wrapper.soil.dxyz[2]))
            )

    def energy(self, t=None):
        """Return incident PAR radiation.

        * If ``t`` is provided (and an hourly meteo CSV was loaded): returns hourly ``PARi`` in
          ``micromol.m-2.s-1`` (matching ``Wheat_wrapper.energy(t)``).
        * If ``t`` is ``None``: returns daily mean incident PAR in ``W.m-2`` for ``current_day``
          (matching ``L_egume_wrapper.energy()``).
        """
        if t is not None and self.meteo is not None:
            return float(self.meteo.loc[t, ["PARi"]].iloc[0])

        cur_day = min(int(self.lsystem.current_day), int(self.meteo_daily["experimental_day"].max()))
        par_mj_day = float(
            self.meteo_daily.loc[self.meteo_daily["experimental_day"] == cur_day, "PAR_incident"].iloc[0]
        )
        return par_mj_day * 1e6 / (3600.0 * 24.0)

    def doy(self, t=None, soil3ds=False):
        """Return Day Of Year (calendar ``1..366``, or cumulative ``soil3ds=True`` across years)."""
        if t is not None and self.meteo is not None:
            col = "DOY_soil3ds" if (soil3ds and "DOY_soil3ds" in self.meteo.columns) else "DOY"
            return int(self.meteo.loc[t, col])

        cur_day = min(int(self.lsystem.current_day), int(self.meteo_daily["experimental_day"].max()))
        col = "DOY_soil3ds" if soil3ds else "DOY"
        return int(self.meteo_daily.loc[self.meteo_daily["experimental_day"] == cur_day, col].iloc[0])

    def hour(self, t):
        """Return hour of day ``[1..24]`` at hourly meteo index ``t``."""
        if self.meteo is not None:
            return int(self.meteo.loc[t, "hour"])
        return int((t % 24) + 1)

    def PARi_next_hours(self, t):
        """Return sum of ``PARi`` over ``[t, t + LIGHT_TIMESTEP)`` (matches ``Wheat_wrapper``)."""
        if self.meteo is None:
            return self.energy()
        end_t = min(t + self.LIGHT_TIMESTEP, int(self.meteo.index.max()) + 1)
        return float(self.meteo.loc[range(t, end_t), ["PARi"]].sum().values[0])

    def next_day_next_hour(self, t):
        """Return ``DOY`` at ``t + SENESCWHEAT_TIMESTEP`` to detect end-of-day transitions."""
        if self.meteo is None:
            return self.doy()
        next_t = min(t + self.SENESCWHEAT_TIMESTEP, int(self.meteo.index.max()))
        return int(self.meteo.loc[next_t, "DOY"])


def passive_lighting(data, energy, DOY, scene, lgrass_wrapper, lighting_wrapper):
    """Run a diagnostic lighting step on an L-Grass scene without mutating assimilate pools."""
    saved_ray = list(lgrass_wrapper.lsystem.Ray)
    saved_biom = list(lgrass_wrapper.lsystem.BiomProd)
    saved_buffers = deepcopy(lgrass_wrapper._ray_24h_buffers)

    lighting_wrapper.run(scenes=[scene], energy=energy, day=DOY, parunit="RG")
    lgrass_wrapper.light_results(energy, lighting_wrapper, daily=True)

    data.setdefault("epsi", []).extend(lgrass_wrapper.epsi)
    data.setdefault("PARa_MJ", []).extend(lgrass_wrapper.last_step_par_mj)
    data.setdefault("t", []).extend([DOY] * lgrass_wrapper.nb_plants)

    lgrass_wrapper.lsystem.Ray = saved_ray
    lgrass_wrapper.lsystem.BiomProd = saved_biom
    lgrass_wrapper._ray_24h_buffers = saved_buffers
    lgrass_wrapper._light_updated_this_step = False
