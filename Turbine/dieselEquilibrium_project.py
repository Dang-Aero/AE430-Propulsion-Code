#################################################################################
############ IMPORT PYTHON OBJECTS AND SET MODEL PARAMETERS #####################
#################################################################################

import numpy as np

import cantera as ct

gas = ct.Solution('diesel.yaml','gas') # initialize a gas obeying the diesel chemical mechanism "diesel.xml"
# 163 species, 1326 reactions

gas2 = ct.Solution('diesel.yaml','gas') # initialize a second gas obeying the diesel chemical mechanism "diesel.xml"
# 163 species, 1326 reactions

Y = np.zeros((163)) # vector of numbers for the mass fraction

fStoich = 0.0675 # stoichiometric fuel ratio for C12H24 combustion
phi = 0.32240 # equivalence ratio
f = fStoich*phi # actual mass ratio
#T3 = 700 # static temperature at 3 (K)

iO2 = gas.species_index('O2');print(iO2)                                # O2 species index
iN2 = gas.species_index('N2');print(iN2)                                # N2 species index
iDiesel1 = gas.species_index('C12H24-1'); print(iDiesel1)     # C12H25-1 species index
iDiesel2 = gas.species_index('C12H24-2'); print(iDiesel2)     # C12H24-2 species index


Y[iN2] = (1-f)*(3.76*28/(3.76*28 + 32))    # N2 mass fraction

Y[iO2] = (1-f)*(32/(3.76*28 + 32))  # O2 mass fraction

Y[iDiesel1] = f    # C12H24-1 mass fraction
Y[iDiesel2] = 0   # C12H24-2 mass fraction

atm = 101325 # 1 atm, in Pa

M3 = 0.0 # Mach number at 3
V3 = 0.0; V4 = 0.0 # zero velocity at 3 and 4
pt3 = 913510 # stagnation pressure at 3, in Pa
piB = 0.98 # burner pressure ratio
Tt3 = 700 # stagnation temperature at 3, in K

p3 = pt3 # zero Mach number, static pressure same as stagnation pressure
T3 = Tt3 # static temperature same as stagnation temperature

gas.TPY = T3, p3, Y

hTotal3 = gas.enthalpy_mass # total static enthalpy
htTotal3 = hTotal3 # zero mach number, static state is same as stagnation

gamma3 = gas.cp_mass/gas.cv_mass # get gamma3
    
gas2.TPY = 298.15, 100000, Y

ht3 = gas.enthalpy_mass + (V3**2)/2 - gas2.enthalpy_mass # get the stagnation sensible enthalpy at 3

gas() # output the gas's initial static state

htTotal4 = htTotal3 # adiabatic means that the total stagnation enthalpy is constant

pt4 = pt3*piB # stagnation pressure at 4

p4 = pt4 # because V4 = 0

gas.TPY = T3, p4, Y # set the new pressure

gas.equilibrate('HP') # equilibrate the gas, at const. total enthalpy and the new pressure

gas() # output the gas' final static state

gamma4 = gas.cp_mass/gas.cv_mass # get gamma3

gas2.TPY = 298.15, 100000, gas.Y

ht4 = gas.enthalpy_mass + (V4**2)/2 - gas2.enthalpy_mass # get the stagnation sensible enthalpy at 4

Qr = ((1+f)*ht4 - ht3)/f # get Qr

iSpecies = 110
iReac = 37

print("gamma3 =", gamma3)
print("gamma4 =", gamma4)
print("Qr =", Qr)

print("Net production of the", iSpecies+1, "-th species:", gas.net_production_rates[iSpecies])
print("Forward rate of the", iReac+1, "-th reaction:", gas.forward_rates_of_progress[iReac])
print("Reverse rate of the", iReac+1, "-th reaction:", gas.reverse_rates_of_progress[iReac])
print("Net rate of the", iReac+1, "-th reaction:", gas.net_rates_of_progress[iReac])
