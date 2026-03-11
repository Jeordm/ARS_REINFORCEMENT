# Alternative reproductive strategies explain asymmetries in reproductive isolation and reinforcement in two Ischnura damselfly species

This README file was generated on 2026-03-05 by Jesús E. Ordaz-Morales

GENERAL INFORMATION

1. Title of Dataset: Alternative reproductive strategies explain asymmetries in reproductive isolation and reinforcement in two Ischnura damselfly species


2. Author Information

    A. Principal Investigator and First Author Contact Information
    Name: Jesús Ernesto Ordaz-Morales
    Institution: Instituto de Ecología, A.C.
    Address: Xalapa, Mexico
    Email: jeoordm@gmail.com / jesus.ordaz@posgrado.ecologia.edu.mx
    ORCID: https://orcid.org/0000-0002-7678-4986

    B. Associate or Co-investigator Contact Information
    Name: Alba Leticia Juárez-Jiménez
    Institution: Benemérita Universidad Autónoma de Puebla / Instituto de Ecología, A.C.
    Address: Puebla, México / Xalapa, México
    Email: aljuarezjimenez@gmail.com
    ORCID: https://orcid.org/0009-0003-9467-1592

    C. Associate or Co-investigator Contact Information
    Name: Miguel Stand-Pérez
    Institution: Instituto de Ecología, A.C.
    Address: Xalapa, México
    Email: mstand20@gmail.com 
    ORCID: https://orcid.org/0000-0003-4381-2992

    D. Associate or Co-investigator Contact Information
    Name: Luis Rodrigo Arce-Valdés
    Institution: Concordia University
    Address: Montreal, Canada
    Email: bio.l.rodrigo.arce@gmail.com
    ORCID: https://orcid.org/0000-0001-6445-7534

    E. Associate or Co-investigator Contact Information
    Name: Andrea Viviana Ballen-Guapacha
    Institution: Instituto de Ecología, A.C.
    Address: Xalapa, México
    Email: aballen66@gmail.com
    ORCID: https://orcid.org/0000-0003-4299-8262

    F. Associate or Co-investigator Contact Information
    Name: Jesús Ramsés Chávez-Ríos
    Institution: Universidad Nacional Autónoma de México
    Address: Tlaxcala, Mexico
    Email: jchavez_rios@iibiomedicas.unam.mx
    ORCID: https://orcid.org/0000-0001-9553-2568

    G. Associate or Co-investigator Contact Information
    Name: Olivia Boasso
    Institution: Universidad Nacional de Río Cuarto
    Address: Cordoba, Argentina
    Email: oboasso@gmail.com
    ORCID: https://orcid.org/0009-0004-0830-3361

    H. Associate or Co-investigator Contact Information
    Name: Nishta Rajan
    Institution: Lund University
    Address: Lund, Sweden
    Email: nishtarajan@gmail.com
    ORCID: https://orcid.org/0009-0000-9522-707X

    I. Associate or Co-investigator Contact Information
    Name: Adolfo Cordero-Rivera
    Institution: Universidade de Vigo
    Address: Pontevedra, Spain
    Email: adolfo.cordero@uvigo.gal
    ORCID: https://orcid.org/0000-0002-5087-3550

    J. Principal Investigator and Corresponding Author Contact Information
    Name: Rosa Ana Sánchez-Guillén
    Institution: Instituto de Ecología, A.C.
    Address: Xalapa, Mexico
    Email: rosa.sanchez@inecol.mx 
    ORCID: https://orcid.org/0000-0001-6024-8321 

3. Related Publication

    A. Arce-Valdés, L. R., Ballén-Guapacha, A. V., Rivas-Torres, A., Chávez-Ríos, J. R., Wellenreuther, M., Hansson, B., & Sánchez Guillén, R. A. (2025a).
       Testing the predictions of reinforcement: Long-term empirical data from a damselfly mottled hybrid zone. Journal of Evolutionary Biology, 38(1), 
       10–27. https://doi.org/10.1093/jeb/voae124

    B. Arce-Valdés, L. R., Swaegers, J., Ballén-Guapacha, A., Chávez-Ríos, J. R., Chauhan, P., Wellenreuther, M., et al. (2025b). Hybridization outcomes reflect context-dependent reproductive isolation in two damselfly hybrid zones. bioRxiv: Evolutionary Biology. https://doi.org/10.64898/2025.12.23.696213
    
    C. Sánchez-Guillén, R. A., Wellenreuther, M., & Cordero Rivera, A. (2012). Strong asymmetry in the relative strengths of prezygotic and postzygotic barriers between two damselfly sister species. Evolution, 66(3), 690–707. https://doi.org/10.1111/j.1558-5646.2011.01469.x

4. Dataset Description
    
     This dataset contains data of five prezygotic reproductive barriers, measured in conspecific mating pairs for Ischnura elegans and I. graellsii, 
     As well as in two reciprocal heterospecific crosses between I. elegans and I. graellsii, used to investigate how alternative reproductive strategies may 
     shape the effect of reinforcement between morphs in polymorphic species. 

     The study focuses on:

     Species: Polymorphic damselfly species; Ischnura elegans and Ischnura graellsii

     Geographic locations: Spain, France, Sweden 

     Date of data collection (range): 2000-2002, 2014-2025

5. File List

     You will find the Raw dataset, R Project, and  scripts, employed in this research. 
     
     IMPORTANT!!! If your intention is TO fully replicate this codes, put all the script and R project in a single file. Then run the scripts as they are ordered (01, 01, etc...). At the end of the replication, you should end with the following structure of folders


01_analysis/
    │
    ├── raw.csv
    │   Raw dataset containing the original observations used in all analyses.
    │
    ├── bin/
    │   Contains all scripts required to run the analyses.
    │
    │   ├── bin.Rproj
    │   │   R project file used to manage the analysis environment.
    │   │
    │   └──
    │      │
    │      ├── 01_bootstrap.R
    │      │   Generates datasets required for the statistical test of reproductive-isolation differences between allopatry and sympatry. 
    │      │   Estimate control values, estimate absolute isolation, and perform a bootstrap analysis to estimate 95% CI values. All the objects 
    │      │   generated with this script Kust be saved to replicate the analysis
    │      │
    │      ├── 02_reproductive_isolation.R
    │      │   Fit models and test for statistical differences in the absolute strength of each reproductive barrier measured in this study. 
    │      │   Generate the marginal means plot.
    │      │
    │      ├── 03_barrier_plots.R
    │      │   Generates plots illustrating absolute reproductive isolation with 95% CI.
    │      │
    │      ├── 04_male_isolation_logistic.R
    │      │   Fits logistic regression models to estimate conspecific mechanical isolation between male mating isolation.
    │      │
    │      └── 05_cumulative.R
    │           Calculates cumulative reproductive isolation across sequential barriers.
    │
    ├── data/
    │   Contains processed datasets generated from the raw data using the 01_bootstrap.R script.
    │       │
    ├── figures/
    │   The figures generated by the analysis scripts are saved here.
    │   These correspond to plots used in the manuscript.
    │
    └── results/
        Contains statistical outputs generated by the analyses.
        ├── Tables/
        │   The tables generated by the analysis scripts are saved here
        │
        ├── post_hoc_tables/
        │   Tables containing post-hoc test results are saved here.
        │
        └── *.RData
            Saved R data containing model outputs and processed results - one per script in the bin folder.

6. Variable Definitions

     raw.csv file contains the following variables:

     Year
         Year in which the data were collected and mating trials were performed.

     Group
         Categorical variable composed of four subvariables:

             Type
                 Factor with two levels indicating the type of cross:
                 Conspecific or Heterospecific.

             Cross
                 Factor with four levels indicating the direction of the cross
                 (male species × female species).

             Morph
                 Factor with three levels indicating the female morph:
                 androchrome (A), gynochrome (G), or male–male tandem attempts (M).
     
             Distribution
                 Factor with three levels indicating the geographic origin of the
                 individuals used in the cross:
                 - allopatry (allopatric populations)
                 - NW (northwest hybrid zone)
                 - NC (north-central hybrid zone)

     MaleXFemale
         Unique identifier of the male and female individuals used in each cross.

     int.Tandem
         Number of tandem attempts performed by the male.

     Tandem
         Number of successful tandems achieved.

     mating
         Number of times the pair successfully achieved the "wheel position".

     N.clutches
         Number of clutches laid by the mated female.

     clutches.with.eggs
         Number of clutches that contained eggs.

     FertilEggs
         Number of fertile eggs laid per female.

     InfertilEggs
         Number of infertile eggs laid per female.

     TotalEggs
         Total number of eggs laid per female.

     Eggs.clutch
         Average number of eggs laid per clutch containing eggs.

     Fertility
         Proportion of fertile eggs relative to the total number of eggs laid per female.

7. Additional Notes

     For doubts about the code structure, please contact Jesús Ernesto Ordaz-Morales and mark a copy to Rosa Ana Sánchez-Guillén