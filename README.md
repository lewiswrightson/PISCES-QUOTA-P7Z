# PISCES-QUOTA-P7Z

PISCES QUOTA P7Z adds an explicit Southern Ocean phytoplankton functional type to PISCES QUOTA P6Z framework (https://github.com/lewiswrightson/PISCES-QUOTA-P6Z, Wrightson et al., 2022).

The model includes an explicit representation of a Southern Ocean diatom baseed on several observed photophysiological traits: Larger photosynthetic antenna, proton-pumping rhodopsin (PPR) an alternative energetic mechanism and photosytem repair.

### Papers:

Wrightson et al (in prep)

### Prerequisites / Getting started:

This code is applicable to the NEMO 4.2.3 release of PISCES QUOTA:

git clone --branch 4.2.3 https://forge.nemo-ocean.eu/nemo/nemo.git nemo_4.2.3

Apply the below to the /cfg directory:

MY_SRC directory

EXPREF directory (namelists, file_def, field_def and other xml files)

Model restart file: https://doi.org/10.5281/zenodo.21531096

### Photophysiological Traits

The traits were designed to be turned on in sequence from 1 to 3. Settings for namelist_pisces_ref.bait.p7z which is set up in the all traits configuration: All Traits ON (1. antenna + 2. PPR + 3. repair)

_No Traits (no Southenrn Ocean traits) namelist settings_

ChlPSU_dt2 = 860.8316   ! Chl per PSU  
damageswitch = 0        ! Photodamage of SO diatoms (1 = on, 0 = off)  
photinh = 0.010         ! Photoinhibition Constant  
qfdtopt = 12.E-6        ! Optimal Fe quota of SO diatoms (12.E-6 = standard, 6.E-6 = SO diatom adaptation following Strzepek et al. 2019)  
pislopedt = 5           ! P-I slope for SO diatoms (5 = standard, 6 = low light adapted)   
PPRdt = 0               ! Proteorhodopsin constant: 0 = No PPR and 0.015 = up to 30%   
repairswitch = 0        ! Repair of Photosystem by Southern Ocean diatoms (1 = on, 0 = off)  

_1. Large Photosynthetic Antenna namelist settings_

ChlPSU_dt2 = 2000 ! Chl per PSU SO diatoms   
damageswitch = 1 ! Photodamage of SO diatoms (1 = on, 0 = off)   
photoinh = 0.010 ! Photoinhibition Constant   
qfdtopt = 6.E-6 ! Optimal Fe quota of SO diatoms (12.E-6 = Standard, 6.E-6 = SO diatom following Strzepek et al. 2019)  
pislopedt = 6 ! P-I slope for SO diatoms (5 = standard, 6 = low light adapted)  

_2. Proton-pumping Rhodopsin (PPR) namelist settings_

PPRdt      = 0.015     ! Proteorhodopsin constant: 0 = No PPR and 0.015 = up to 30% increase in growth! following Strauss et al., 2023  

_3. Photosystem Repair namelist settings_

repairswitch = 1  ! Repair of Photosystem by Southern Ocean diatoms (1 = on, 0 = off)  

### Installing: 

The configuration is compiled using ./makenemo -r P7Z

### Authors:

Lewis Wrightson and Alessandro Tagliabue 

### Acknowledgements:

This work was supported by the Natural Environment Research Council grant NE/X014908/1 awarded to Alessandro Tagliabue.
