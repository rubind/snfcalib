import numpy as np
from astropy.io import ascii, fits
from matplotlib import pyplot as plt

def vac_to_air(wave):

   s = 1e4/wave

   # Ciddor - from APOGEE docs
   #return wave/(1 + 5.792105e-2/(238.0185 - s**2) + 1.67917e-03/(57.362 - s**2))
   # Birch and Downs (1994, Metrologia, 31, 315) 
   return  wave/(1 + 0.0000834254 + 0.02406147 / (130 - s**2) + 0.00015998 / (38.9 - s**2))

def new_buton13():

   with open('buton13.dat','r') as f:
       buton13 = ascii.read('buton13.dat')
    
   h = (buton13['k_Ozone'] < 1e-06)
   buton13['k_Ozone'][h] = 1e-06

   with open('Ozone_SerdyuchenkoGorshelevVersionJuly2013.dat','r') as f:
       ozone14 = ascii.read('Ozone_SerdyuchenkoGorshelevVersionJuly2013.dat',data_start=73)

   ozone14['col1'].name      = 'Vac_Wavelength'
   ozone14['col9'].name      = 'O3_223K'
   ozone14['Vac_Wavelength'] = ozone14['Vac_Wavelength']*10
   ozone14['Wavelength']     = vac_to_air(ozone14['Vac_Wavelength'])

   buton13_norm = np.mean(buton13['k_Ozone'][(np.abs(buton13['Wavelength'] - 5900) < 150)])
   ozone14_norm = np.mean(ozone14['O3_223K'][(np.abs(ozone14['Wavelength'] - 5900) < 150)])

   new_ozone = np.interp(buton13['Wavelength'],ozone14['Wavelength'],ozone14['O3_223K']*buton13_norm/ozone14_norm)
   #new_ext   = buton13['k_Total'] - buton13['k_Ozone'] + new_ozone
   new_ext   = buton13['k_Rayleigh'] + 0.60*buton13['k_Aerosol'] + new_ozone

   return buton13['Wavelength'], new_ext


# Read the model for the 'k' term, aka, extinction + instrument altitude effect

airmass_term = ascii.read('all_atm_hyperparams.txt',delimiter='\s')
airmass_term.sort('wave')

fig = plt.figure(figsize=(10,6))

plt.axvspan(5098,5150,color='c',alpha=0.2,label='SNIFS dichroic crossover')
plt.axvspan(7580,7700,color='r',alpha=0.1,label=r'O$_2$')
plt.axvspan(6860,6950,color='r',alpha=0.1)
plt.axvspan(6280-14,6280+30,color='r',alpha=0.1)

plt.axvspan(7155,7325,color='y',alpha=0.1,label=r'H$_2$O')
plt.axvspan(8120,8345,color='y',alpha=0.1)
plt.axvspan(8940,9190,color='y',alpha=0.1)
plt.axvspan(9270,9395,color='y',alpha=0.1)

# Ca II H & K - slight bleed-through
#plt.axvline(3968.47,color='g',alpha=0.5)
#plt.axvline(3933.66,color='g',alpha=0.5)


koff = 0.02

plt.plot(airmass_term['wave'],airmass_term['atm_k_0']+koff,linewidth=1,color='b',label=r'$k + 0.02$')

plt.fill_between(airmass_term['wave'],
                 airmass_term['atm_k_0']+koff+airmass_term['atm_sig_k'],
                 airmass_term['atm_k_0']+koff-airmass_term['atm_sig_k'],color='b',alpha=0.2)  #,label=r'$k$ dispersion')

wave, ext = new_buton13()

plt.plot(wave,ext,'r:',label='B13 updated')


plt.axhline(0.0,color='k',alpha=0.5)
plt.xlim([3300,9300])
plt.ylim([0.0,0.65])
plt.xlabel('Wavelength')
plt.ylabel('Airmass Dependence')
plt.legend()
plt.show()
fig.savefig('Airmass_dependence_for_paper.pdf',bbox_inches='tight',format='pdf',dpi=600)
plt.close()
