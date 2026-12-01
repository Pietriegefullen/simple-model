
import numpy as np

import CONSTANTS


ACETATE = 'CH3COOH' # (not CH3COO-)

GAS_POOLS = ['CO2', 'CH4', 'H2', 'H_plus', 'HCO3']

HENRYS_DICT = {'CO2' : {'H_cp_Standard': 3.4*1e-4,
                         'H_cp_temp':    2400                  },

               'CH4' : {'H_cp_Standard': 1.4*1e-5,
                            'H_cp_temp':    1700                },

               'H2' : {'H_cp_Standard': 7.7*1e-6,
                         'H_cp_temp':    500              },
               
               #'H2O': {'H_cp_Standard': 0, 
               #          'H_cp_temp':   0              }
               }

GIBBS_FORMATION = {'Acetate' :  -396.6*1e3,    # Tabellenwerte üblicherweise in kJ /mol, hier J/mol
                   'Fe3'     :  -4.6*1e3 , 
                   'Fe2'     :  -78.*1e3,
                   'CO2'     :  -386.36*1e3, # Wert für aq!
                   'H2'      :   17.55*1e3, # Wert für aq!
                   'CH4'     :  -34.4*1e3  ,# Wert für aq!
                   'HCO3'    :  -586.85 * 1e3, # # Wert für aq!
                   'H2O'    :   -237.178408 *1e3,
                   'H_plus' :          0}  

ENTHALPY_CHANGE = {'Acetate' :  -484.9*1e3,    # Tabellenwerte üblicherweise in kJ /mol, hier J/mol
                   'Fe3'     :  -47.7*1e3 , 
                   'Fe2'     :  -87.9*1e3,
                   'CO2'     :  -413.2*1e3, # Wert für aq!
                   'H2'      :   -4.2*1e3, # Wert für aq!
                   'CH4'     :  -87.6*1e3  ,# Wert für aq!
                   'HCO3'    :  -691.1 * 1e3, # # Wert für aq!
                   'H2O'    :   -285.83 *1e3,
                   'H_plus' :          0}  

def C_atoms(substance):
    sources = {'CO2': 1,
               'Acetate': 2,
               'DOC': 1 }
    return sources[substance]

def henrys_law(substance):
    if not substance in HENRYS_DICT:
        raise NotImplementedError()

    R = CONSTANTS.GAS_CONSTANT
    T = CONSTANTS.SPECIMEN_TEMPERATURE
    T_std = CONSTANTS.STANDARD_TEMPERATURE

    C_cp = HENRYS_DICT[substance]['H_cp_temp']
    H_cp_Standard = HENRYS_DICT[substance]['H_cp_Standard']

    H_cc = H_cp_Standard * R * T *  np.exp(C_cp * (1/T - 1/T_std))
    return H_cc

def dimensionless_henry_solubility(SYSTEM):
    henrys_values = []
    for pool in SYSTEM:
        if not pool in GAS_POOLS:
            henrys_values.append(1.0)
            continue
        value = henrys_law(pool)
        henrys_values.append(value)
    h_cc_vector = np.reshape(henrys_values, (-1,))
    return h_cc_vector


