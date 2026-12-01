from model_v0_5_0 import chemistry, pathways, model
import parameters
import CONSTANTS
T = CONSTANTS.SPECIMEN_TEMPERATURE
Tstd = CONSTANTS.STANDARD_TEMPERATURE

mp = parameters.ModelParameters()

for pwy in [pathways.Fe3(mp),  pathways.Homo(mp), pathways.Aceto(mp), pathways.Hydro(mp)]:
    deltaH_rstd = 0
    for reag, sign in zip([pwy.products, pwy.educts], [1., -1.]):
        for subst in reag:
            gamma = subst.stoichiometry
            enth = chemistry.ENTHALPY_CHANGE[subst.name]
            deltaH_rstd += sign*gamma*enth
    korr = deltaH_rstd * (1-T/Tstd)
    print('korr', korr*1e-3, 'Delta H', deltaH_rstd*1e-3, 'kJ mol-1', pwy)
