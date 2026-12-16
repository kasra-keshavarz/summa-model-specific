"""
Default dictionaries mainly to define local and global attributes of
NetCDF files (xarray.Dataset objects).
"""

from .__about__ import __version__


attributes_global_attrs_default = {
    'author': 'University of Calgary',
    'license': 'GNU General Public License v3 (or any later version)',
    'workflow': ("Created by SUMMA automated configuration scripts (SUMMAFlow)"
        f" version {__version__}"),
}


attributes_local_attrs_default = {
    'hruId': {
        'long_name': 'Index of hydrological response unit (HRU)',
        'units': 'dimensionless',
        },
    'gruId': {
        'long_name': 'Index of grouped response unit (GRU)',
        'units': 'dimensionless',
        },
    'hru2gruId': {
        'long_name': 'Index of GRU to which the HRU belongs',
        'units': 'dimensionless',
        },
    'downHRUindex': {
        'long_name': 'Index of downslope HRU (0 = basin outlet)',
        'units': 'dimensionless',
        },
    'longitude': {
       'long_name': 'Longitude of HRUs centroid',
       'standard_name': 'longitude',
       'unit': 'degrees_east',
        },
    'latitude': {
        'long_name': 'Latitude of HRUs centroid',
        'standard_name': 'latitude',
        'unit': 'degress_north',
        },
    'elevation': {
        'long_name': 'Mean HRU elevation',
        },
    'HRUarea': {
        'long_name': 'Area of HRU',
        },
    'tan_slope': {
        'long_name': 'Average tangent slope of HRU',
        'units': 'dimensionless',
        },
    'contourLength': {
        'long_name': 'Contour length of HRU',
        },
    'slopeTypeIndex': {
        'long_name': 'Index defining slop',
        'units': 'dimensionless',
        },
    'soilTypeIndex': {
        'long_name': 'Index defining soil type',
        'units': 'dimensionless',
        },
    'vegTypeIndex': {
        'long_name': 'Index defining vegetation type',
        'units': 'dimensionless',
        },
    'mHeight': {
        'long_name': 'Measurement height above bare ground',
        },
}


cold_state_local_attrs_default = {
    'hruId': {
        'long_name': 'Index of hydrological response unit (HRU)',
        'units': 'dimensionless',
        },
    'dt_init': {
        'long_name': 'Time step size of forcing data',
        'units': 'second',
        },
    'nSoil': {
        'long_name': 'Number of soil layers',
        'units': 'dimensionless',
        },
    'nSnow': {
        'long_name': 'Number of snow layers',
        'units': 'dimensionless',
        },
    'scalarCanopyIce': {
        'long_name': 'Mass of ice on the vegetation canopy',
        'units': 'kilogram / meter ** 2',
        },
    'scalarCanopyLiq': {
        'long_name': 'Mass of liquid water on the vegetation canopy',
        'units': 'kilogram / meter ** 2',
        },
    'scalarCanairTemp': {
        'long_name': 'Temperature of the canopy air space',
        'units': 'pascal',
        },
    'scalarCanopyTemp': {
        'long_name': 'Temperature of the vegetation canopy',
        'units': 'kelvin',
        },
    'scalarSnowAlbedo': {
        'long_name': 'Snow albedo for the entire spectral band',
        'units': 'dimensionless',
        },
    'scalarSnowDepth': {
        'long_name': 'Total snow depth',
        'units': 'meter',
        },
    'scalarSWE': {
        'long_name': 'Snow water equivalent',
        'units': 'kilogram / meter ** 2',
        },
    'scalarSfcMeltPond': {
        'long_name': 'Ponded water caused by melt of the "snow without a layer"	',
        'units': 'kilogram / meter ** 2',
        },
    'scalarAquiferStorage': {
        'long_name': 'Relative aquifer storage; above bottom of the soil profile',
        'units': 'meter',
        },
    'mLayerDepth': {
        'long_name': 'Depth of each layer',
        'units': 'meter',
        },
    'iLayerHeight': {
        'long_name': 'Height of the layer interface; top of soil is 0.',
        'units': 'meter',
        },
    'mLayerTemp': {
        'long_name': 'Temperature of each layer',
        'units': 'kelvin',
        },
    'mLayerVolFracIce': {
        'long_name': 'Volumetric fraction of ice in each layer',
        'units': 'dimensionless',
        },
    'mLayerVolFracLiq': {
        'long_name': 'Volumetric fraction of liquid water in each layer',
        'units': 'dimensionless',
        },
    'mLayerMatricHead': {
        'long_name': 'Matric head of water in the soil',
        'units': 'dimensionless',
        },
}


cold_state_global_attrs_default = {
    'author': 'University of Calgary',
    'license': 'GNU General Public License v3 (or any later version)',
    'workflow': (
        'Create a cold state .nc file for initial SUMMA runs; '
        'Created by SUMMA automated configuration scripts (SUMMAFlow) '
        f'version {__version__}'
        ),
}


trial_params_local_attrs_default = {
    'hruId': {
        'long_name': 'Index of hydrological response unit (HRU)',
        'units': 'dimensionless',
        },
    'gruId': {
        'long_name': 'Index of grouped response unit (GRU)',
        'units': 'dimensionless',
        },
}


trial_params_global_attrs_default = {
    'author': 'University of Calgary',
    'license': 'GNU General Public License v3 (or any later version)',
    'workflow': (
        'Create a trial parameter .nc file for initial SUMMA runs; '
        'Created by SUMMA automated configuration package (SUMMAFlow) '
        f'version {__version__}'
        ),
}


forcing_local_attrs_default = {
    'latitude': {
        },
    'longitude': {
        },
    'hruId': {
        },
    'airpres': {
        },
    'LWRadAtm': {
        },
    'SWRadAtm': {
        },
    'pptrate': {
        },
    'airtemp': {
        },
    'spechum': {
        },
    'windspd': {
        },
    'data_step': {
        'long_name': 'Length of time step',
        'units': 'second',
        },
}


forcing_global_attrs_default = {
    'author': 'University of Calgary',
    'license': 'GNU General Public License v3 (or any later version)',
    'workflow': (
        'Created by SUMMA automated configuration package (SUMMAFlow) '
        f'version {__version__}'
        ),
}


# Specification of all SUMMA v4.5.0-exp model decisions. The order of entries
# defines the order in which decisions are written to modelDecisions.txt.
# Each entry includes the default option, a short description, and the valid
# options together with their descriptions for documentation purposes.
model_decisions_spec = {
    'soilCatTbl': {
        'default': 'ROSETTA',
        'description': 'soil-category dataset',
        'options': {
            'STAS': 'STATSGO dataset',
            'STAS-RUC': '??',
            'ROSETTA': 'merged Rosetta table with STAS-RUC',
        },
    },
    'vegeParTbl': {
        'default': 'MODIFIED_IGBP_MODIS_NOAH',
        'description': 'vegetation category dataset',
        'options': {
            'USGS': 'USGS 24/27 category dataset',
            'MODIFIED_IGBP_MODIS_NOAH': 'MODIS 20-category dataset',
            'plumberCABLE': 'vegetation parameters tuned for PLUMBER CABLE',
            'plumberCHTESSEL': 'vegetation parameters tuned for PLUMBER CH-TESSEL',
            'plumberSUMMA': 'vegetation parameters tuned for PLUMBER SUMMA',
        },
    },
    'soilStress': {
        'default': 'NoahType',
        'description': 'choice of function for the soil moisture control on stomatal resistance',
        'options': {
            'NoahType': 'thresholded linear function of volumetric liquid water content',
            'CLM_Type': 'thresholded linear function of matric head',
            'SiB_Type': 'exponential of the log of matric head',
        },
    },
    'stomResist': {
        'default': 'BallBerry',
        'description': 'choice of function for stomatal resistance',
        'options': {
            'BallBerry': 'Ball-Berry',
            'Jarvis': 'Jarvis',
            'simpleResistance': 'simple resistance formulation',
            'BallBerryFlex': 'flexible Ball-Berry scheme',
            'BallBerryTest': 'flexible Ball-Berry scheme (testing)',
        },
    },
    'bbTempFunc': {
        'default': 'q10Func',
        'description': 'Ball-Berry leaf-temperature control on photosynthesis',
        'options': {
            'q10Func': 'Q10 function (as in CLM4 and Noah-MP)',
            'Arrhenius': 'Arrhenius function (as in CLM5 and CABLE)',
        },
    },
    'bbHumdFunc': {
        'default': 'humidLeafSurface',
        'description': 'Ball-Berry humidity control on stomatal resistance',
        'options': {
            'humidLeafSurface': 'humidity at the leaf surface (Bonan et al., 2011)',
            'scaledHyperbolic': 'scaled hyperbolic function (Leuning et al., 1995)',
        },
    },
    'bbElecFunc': {
        'default': 'linear',
        'description': 'Ball-Berry dependence of photosynthesis on PAR',
        'options': {
            'linear': 'linear function (as in CLM4 and Noah-MP)',
            'linearJmax': 'linear Jmax function (as in CABLE)',
            'quadraticJmax': 'quadratic Jmax function (as in SSiB and CLM5)',
        },
    },
    'bbCO2point': {
        'default': 'origBWB',
        'description': 'Ball-Berry use of the CO2 compensation point',
        'options': {
            'origBWB': 'original Ball-Woodrow-Berry formulation',
            'Leuning': 'Leuning formulation using the CO2 compensation point',
        },
    },
    'bbNumerics': {
        'default': 'NoahMPsolution',
        'description': 'Ball-Berry iterative solution method',
        'options': {
            'NoahMPsolution': 'fixed-point iteration, maximum 3 iterations',
            'newtonRaphson': 'full Newton-Raphson iteration to convergence',
        },
    },
    'bbAssimFnc': {
        'default': 'minFunc',
        'description': 'Ball-Berry controls on carbon assimilation',
        'options': {
            'colimitation': 'smooth co-limitation of the three assimilation controls',
            'minFunc': 'minimum of the three assimilation controls (as in Noah-MP)',
        },
    },
    'bbCanIntg8': {
        'default': 'constantScaling',
        'description': 'Ball-Berry leaf-to-canopy scaling of photosynthesis',
        'options': {
            'constantScaling': 'constant scaling factor from leaf to canopy',
            'laiScaling': 'exponential function of LAI',
        },
    },
    'num_method': {
        'default': 'homegrown',
        'description': 'choice of numerical method',
        'options': {
            'homegrown': 'home-grown backward Euler',
            'kinsol': 'SUNDIALS backward Euler solution using Kinsol',
            'ida': 'SUNDIALS solution using IDA',
            'itertive': 'backward-compatible alias for homegrown',
        },
    },
    'fDerivMeth': {
        'default': 'analytic',
        'description': 'method used to calculate flux derivatives',
        'options': {
            'numericl': 'numerical derivatives (only works with SUNDIALS)',
            'analytic': 'analytical derivatives',
        },
    },
    'LAI_method': {
        'default': 'monTable',
        'description': 'choice of method to determine LAI and SAI',
        'options': {
            'monTable': 'LAI/SAI taken directly from a monthly table for different vegetation classes',
            'specified': 'LAI/SAI computed from green vegetation fraction and winterSAI and summerLAI parameters',
        },
    },
    'cIntercept': {
        'default': 'notPopulatedYet',
        'description': 'choice of canopy interception parameterization',
        'options': {
            'notPopulatedYet': 'undefined (backward compatibility)',
            'sparseCanopy': 'fixed fraction throughfall and canopy storage threshold',
            'storageFunc': 'throughfall as a function of relative canopy storage',
        },
    },
    'f_Richards': {
        'default': 'mixdform',
        'description': "form of Richards' equation",
        'options': {
            'mixdform': 'mixed (head/moisture) form of Richards\' equation',
            'notPopulatedYet': 'undefined (backward compatibility; resolves to mixdform)',
        },
    },
    'groundwatr': {
        'default': 'bigBuckt',
        'description': 'choice of groundwater parameterization',
        'options': {
            'qTopmodl': 'topmodel parameterization',
            'bigBuckt': 'a big bucket (lumped aquifer model)',
            'noXplict': 'no explicit groundwater parameterization',
        },
    },
    'hc_profile': {
        'default': 'constant',
        'description': 'choice of hydraulic conductivity profile',
        'options': {
            'constant': 'constant hydraulic conductivity with depth (not allowed with groundwatr == qTopmodl)',
            'pow_prof': 'power-law profile (original TOPMODEL-ish form)',
            'exp_prof': 'exponential profile, only for >=v4.1 (used internally for glacier debris; not allowed with groundwatr == qTopmodl)',
        },
    },
    'bcUpprTdyn': {
        'default': 'nrg_flux',
        'description': 'choice of upper boundary conditions for thermodynamics',
        'options': {
            'presTemp': 'prescribed temperature',
            'nrg_flux': 'energy flux',
            'zeroFlux': 'zero flux',
        },
    },
    'bcLowrTdyn': {
        'default': 'zeroFlux',
        'description': 'choice of lower boundary conditions for thermodynamics',
        'options': {
            'presTemp': 'prescribed temperature',
            'zeroFlux': 'zero flux',
        },
    },
    'bcUpprSoiH': {
        'default': 'liq_flux',
        'description': 'choice of upper boundary conditions for soil hydrology',
        'options': {
            'presHead': "prescribed head (volumetric liquid water content for mixed form of Richards' eqn)",
            'liq_flux': 'liquid water flux',
        },
    },
    'bcLowrSoiH': {
        'default': 'drainage',
        'description': 'choice of lower boundary conditions for soil hydrology',
        'options': {
            'drainage': 'free draining',
            'presHead': "prescribed head (volumetric liquid water content for mixed form of Richards' eqn)",
            'bottmPsi': 'function of matric head in the lower-most layer',
            'zeroFlux': 'zero flux',
        },
    },
    'veg_traits': {
        'default': 'Raupach_BLM1994',
        'description': 'choice of parameterization for vegetation roughness length and displacement height',
        'options': {
            'Raupach_BLM1994': 'Raupach (BLM 1994) "Simplified expressions..."',
            'CM_QJRMS1988': 'Choudhury and Monteith (QJRMS 1998) "A four layer model for the heat budget..."',
            'vegTypeTable': 'constant parameters dependent on the vegetation type',
        },
    },
    'rootProfil': {
        'default': 'powerLaw',
        'description': 'choice of parameterization for the rooting profile',
        'options': {
            'powerLaw': 'simple power-law rooting profile',
            'doubleExp': 'double-exponential rooting profile',
            'notPopulatedYet': 'undefined (backward compatibility; resolves to powerLaw)',
        },
    },
    'canopyEmis': {
        'default': 'difTrans',
        'description': 'choice of parameterization for canopy emissivity',
        'options': {
            'simplExp': 'simple exponential function',
            'difTrans': 'parameterized as a function of diffuse transmissivity',
        },
    },
    'snowIncept': {
        'default': 'lightSnow',
        'description': 'choice of parameterization for snow interception',
        'options': {
            'stickySnow': 'maximum interception capacity an increasing function of temperature',
            'lightSnow': 'maximum interception capacity an inverse function of new snow density',
        },
    },
    'windPrfile': {
        'default': 'logBelowCanopy',
        'description': 'choice of wind profile',
        'options': {
            'exponential': 'exponential wind profile extends to the surface',
            'logBelowCanopy': 'logarithmic profile below the vegetation canopy',
        },
    },
    'astability': {
        'default': 'louisinv',
        'description': 'choice of stability function',
        'options': {
            'standard': 'standard MO similarity, a la Anderson (1979)',
            'louisinv': 'Louis (1979) inverse power function',
            'mahrtexp': 'Mahrt (1987) exponential function',
        },
    },
    'compaction': {
        'default': 'anderson',
        'description': 'choice of compaction routine',
        'options': {
            'consettl': 'constant settlement rate',
            'anderson': 'semi-empirical method of Anderson (1976)',
        },
    },
    'snowLayers': {
        'default': 'CLM_2010',
        'description': 'choice of method to combine and sub-divide snow layers',
        'options': {
            'CLM_2010': 'CLM option: combination/sub-dividion rules depend on layer index',
            'jrdn1991': 'SNTHERM option: same combination/sub-dividion rules applied to all layers',
        },
    },
    'thCondSnow': {
        'default': 'jrdn1991',
        'description': 'choice of thermal conductivity representation for snow',
        'options': {
            'tyen1965': 'Yen (1965)',
            'melr1977': 'Mellor (1977)',
            'jrdn1991': 'Jordan (1991)',
            'smnv2000': 'Smirnova et al. (2000)',
        },
    },
    'thCondSoil': {
        'default': 'funcSoilWet',
        'description': 'choice of thermal conductivity representation for soil',
        'options': {
            'funcSoilWet': 'function of soil wetness',
            'mixConstit': 'mixture of constituents',
            'hanssonVZJ': 'test case for the mizoguchi lab experiment, Hansson et al. VZJ 2004',
        },
    },
    'canopySrad': {
        'default': 'BeersLaw',
        'description': 'choice of canopy shortwave radiation method',
        'options': {
            'noah_mp': 'full Noah-MP implementation (including albedo)',
            'CLM_2stream': 'CLM 2-stream model (see CLM documentation)',
            'UEB_2stream': 'UEB 2-stream model (Mahat and Tarboton, WRR 2011)',
            'NL_scatter': 'Simplified method Nijssen and Lettenmaier (JGR 1999)',
            'BeersLaw': "Beer's Law (as implemented in VIC)",
        },
    },
    'alb_method': {
        'default': 'conDecay',
        'description': 'choice of albedo representation',
        'options': {
            'conDecay': 'constant decay rate (e.g., VIC, CLASS)',
            'varDecay': 'variable decay rate (e.g., BATS approach, with destructive metamorphism + soot content)',
        },
    },
    'spatial_gw': {
        'default': 'localColumn',
        'description': 'choice of method for the spatial representation of groundwater',
        'options': {
            'localColumn': 'separate groundwater representation in each local soil column',
            'singleBasin': 'single groundwater store over the entire basin',
        },
    },
    'subRouting': {
        'default': 'qInstant',
        'description': 'choice of method for sub-grid routing',
        'options': {
            'timeDlay': 'time-delay histogram',
            'qInstant': 'instantaneous routing',
        },
    },
    'snowDenNew': {
        'default': 'hedAndPom',
        'description': 'choice of method for new snow density',
        'options': {
            'hedAndPom': 'Hedstrom and Pomeroy (1998) exponential relation',
            'anderson': 'Anderson (1976) temperature relation',
            'pahaut_76': 'Pahaut (1976) temperature and wind relation',
            'constDens': 'constant new-snow density',
            'notPopulatedYet': 'undefined (backward compatibility; resolves to hedAndPom)',
        },
    },
    'snowUnload': {
        'default': 'meltDripUnload',
        'description': 'choice of parameterization for snow unloading from canopy',
        'options': {
            'meltDripUnload': 'temperature-driven unloading plus liquid drip',
            'windUnload': 'temperature- and wind-driven unloading',
            'notPopulatedYet': 'undefined (backward compatibility; resolves to meltDripUnload)',
        },
    },
    'nrgConserv': {
        'default': 'enthalpyForm',
        'description': 'choice of variable in energy equations (BE residual or IDA state variable)',
        'options': {
            'closedForm': 'use temperature with closed form heat capacity',
            'enthalpyForm': 'use enthalpy with soil temperature-enthalpy lookup tables',
            'enthalpyFormAN': 'use enthalpy with soil temperature-enthalpy analytical solutions',
        },
    },
    'aquiferIni': {
        'default': 'fullStart',
        'description': 'choice of full or empty aquifer at start',
        'options': {
            'fullStart': 'start with full aquifer (or initial-conditions value)',
            'emptyStart': 'start with empty aquifer',
            'notPopulatedYet': 'undefined (backward compatibility; resolves to fullStart)',
        },
    },
    'infRateMax': {
        'default': 'GreenAmpt',
        'description': 'choice of infiltration rate method',
        'options': {
            'GreenAmpt': 'Green-Ampt',
            'topmodel_GA': 'Green-Ampt with TOPMODEL conductivity rate',
            'noInfExc': 'no infiltration excess runoff (saturation excess may still occur)',
            'notPopulatedYet': 'undefined (only with num_method=itertive; resolves to topmodel_GA)',
        },
    },
    'surfRun_SE': {
        'default': 'homegrown_SE',
        'description': 'choice of saturation excess (SE) surface runoff parameterization',
        'options': {
            'zero_SE': 'zero SE surface runoff',
            'homegrown_SE': "SE component of SUMMA's original liquid flux parameterization (default)",
            'FUSEPRMS': 'FUSE PRMS surface runoff parameterization',
            'FUSEAVIC': 'FUSE ARNO/VIC surface runoff parameterization',
            'FUSETOPM': 'FUSE TOPMODEL surface runoff parameterization',
            'notPopulatedYet': 'undefined (backward compatibility; resolves to homegrown_SE)',
        },
    },
    'read_force': {
        'default': 'readPerStep',
        'description': 'method used to read forcing data',
        'options': {
            'readPerStep': 'read forcing data per time step (default)',
            'readFullSeries': 'read full forcing series in a buffered read',
            'notPopulatedYet': 'undefined (backward compatibility; resolves to readPerStep)',
        },
    },
    'write_buff': {
        'default': 'writePerStep',
        'description': 'method used to write model output',
        'options': {
            'writePerStep': 'write model output per time step (default)',
            'writeFullSeries': 'write all data for a given output file in a buffered read',
            'notPopulatedYet': 'undefined (backward compatibility; resolves to writePerStep)',
        },
    },
}

# Reference-compatible padding width for each decision's option list.
for _decision_spec in model_decisions_spec.values():
    _decision_spec['option_width'] = max(
        10,
        max(len(option) for option in _decision_spec['options']) + 1,
    )


model_decisions_default = {
    'comments': {
        name: f"({index:02d}) {spec['description']}"
        for index, (name, spec) in enumerate(
            model_decisions_spec.items(), start=1
        )
    },
    'models': {
        name: spec['default']
        for name, spec in model_decisions_spec.items()
    },
}


default_dims = {
    'hru': 'hru',
    'gru': 'gru',
}
