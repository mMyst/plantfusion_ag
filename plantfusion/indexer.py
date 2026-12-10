"""
    Contains class Indexer

"""


class Indexer:
    """Index management tool between the FSPM wrappers

    Note
    ----
    Each list is list of strings where each element is an FSPM instance name
    exemple: ``global_order = ["fspm1", "fspm2", "fspm3"]``

    Parameters
    ----------
    global_order : list, optional
        ordered list of all FSPM in your simulation, by default []
    wheat_names : list, optional
        ordered list of all instances of wheat wrappers in your simulation, by default []
    legume_names : list, optional
        ordered list of all instances of l-egume wrappers in your simulation, by default []
    other_names : list, optional
        ordered list of all instances of custom wrappers not in plantfusion in your simulation, by default []
    lgrass_names : list, optional
        ordered list of all instances of l-grass wrappers in your simulation, by default []

    """

    def __init__(self, global_order=None, wheat_names=None, legume_names=None, other_names=None, lgrass_names=None) -> None:
        """Constructor, initialize simulation lists of FSPM
        """        
        self.global_order: list = list(global_order) if global_order is not None else []
        self.wheat_names: list = list(wheat_names) if wheat_names is not None else []
        self.legume_names: list = list(legume_names) if legume_names is not None else []
        self.other_names: list = list(other_names) if other_names is not None else []
        self.lgrass_names: list = list(lgrass_names) if lgrass_names is not None else []

        self.legume_active: bool = self.legume_names != []
        self.wheat_active: bool = self.wheat_names != []
        self.lgrass_active: bool = self.lgrass_names != []

        self.legume_number_of_species: list = [1] * len(self.legume_names)

        self.wheat_index: list = [self.global_order.index(name) for name in self.wheat_names if name in self.global_order]
        self.legume_index: list = [self.global_order.index(name) for name in self.legume_names if name in self.global_order]
        self.lgrass_index: list = [self.global_order.index(name) for name in self.lgrass_names if name in self.global_order]
        self.other_index: list = [self.global_order.index(name) for name in self.other_names if name in self.global_order]

    def update_legume_several_species(self, name, number_of_species=None):
        """Updates all ordered list of FSPM wrappers if one instance of l-egume wrapper has several species involved

        Parameters
        ----------
        name : string
            instance name
        number_of_species : int, optional
            number of plant species in the l-egume instance, by default None
        """        
        global_id = self.global_order.index(name)
        legume_id = self.legume_names.index(name)

        if number_of_species is not None:
            self.legume_number_of_species[legume_id] = number_of_species

        # insert another instance name
        for i in range(self.legume_number_of_species[legume_id] - 1):
            self.global_order.insert(global_id, name)
            self.legume_names.insert(legume_id, name)

        # update global index of each fspm
        self.wheat_index = [self.global_order.index(name) for name in self.wheat_names if name in self.global_order]
        self.lgrass_index = [self.global_order.index(name) for name in self.lgrass_names if name in self.global_order]
        self.other_index = [self.global_order.index(name) for name in self.other_names if name in self.global_order]
        self.legume_index = []
        n_before = ""
        for n in self.legume_names:
            if n != n_before:
                self.legume_index.extend([index for index, item in enumerate(self.global_order) if item == n])
                n_before = n

    def light_scenes_mgmt(self, scenes_dict):
        """Return an ordered list of geometric scenes following ``global_order`` list from an unordered dict

        Parameters
        ----------
        scenes_dict : dict
            each entry is ``{ fspm instance name : geometric scene }``

        Returns
        -------
        list
            ordered list of geomtric scenes following ``global_order`` list
        """        
        scenes = [0.0] * len(self.global_order)
        for name, geo in scenes_dict.items():
            scenes[self.global_order.index(name)] = geo
        return scenes

    def soil_inputs(self, soil_dict):
        """Return ordered lists of soil list following ``global_order`` list from an unordered dict

        Parameters
        ----------
        soil_dict : dict
            each entry is ``{ fspm instance name : soil scenes }`` where soil scenes is a 4-tuple of each soil input list of the fspm instance

        Returns
        -------
        4-tuple
            each element of the tuple is an ordered list of soil inputs following ``global_order``
        """        
        out = [[0.0] * len(self.global_order) for i in range(4)]
        for name, tuple_var in soil_dict.items():
            for v, w in zip(out, tuple_var):
                v[self.global_order.index(name)] = w

        return tuple(out)
