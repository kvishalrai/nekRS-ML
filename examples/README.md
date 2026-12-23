# Demonstrated features 

|                          | GAB | KTC | LMA | TPF | MVC | HMI | EDN | CHT | HIT | TCW | PHW |
|--------------------------|-----|-----|-----|-----|-----|-----|-----|-----|-----|-----|-----|
| iofld                    |     |     |     |  x  |     |     |     |     |     |     |     |
| in-situ viz              |     |     |     |  x  |     |     |     |     |     |     |     |
| lowMach                  |     |     |  x  |     |  x  |     |     |     |     |     |     |
| varying p0th             |     |     |     |     |  x  |     |     |     |     |     |     |
| inflow recycling         |     |     |     |  x  |     |     |     |     |     |     |     |
| user source term         |  x  |  x  |  x  |  x  |  x  |     |     |     |  x  |     |     |
| implicit linear source   |     |     |     |     |     |     |     |     |  x  |     |     |
| scalar transport         |  x  |  x  |  x  |     |  x  |     |     |  x  |     |     |     |
| variable props           |  x  |  x  |  x  |     |  x  |     |     |     |     |     |  x  |
| Dirichlet BC             |  x  |     |  x  |     |     |  x  |  x  |  x  |     |     |     |
| flux (Neumann) BC        |  x  |     |     |     |     |     |     |  x  |     |     |     |
| traction BC              |  x  |     |     |     |     |     |     |     |     |  x  |  x  |
| sym BC                   |     |  x  |     |     |  x  |  x  |     |     |     |     |     |
| user BC data (usrwrk)    |  x  |     |     |     |     |     |     |     |     |  x  |  x  |
| turbulent outflow (Dong) |     |     |     |     |     |  x  |     |     |     |     |     |
| variable dt              |  x  |     |     |  x  |     |     |     |     |     |     |     |
| OIFS/subcycling          |  x  |     |     |  x  |     |     |  x  |     |     |     |     |
| Lagrangian particles     |     |     |     |     |     |  x  |     |     |     |     |     |
| point interpolation      |  x  |  x  |     |     |     |  x  |     |     |     |  x  |  x  |
| extract line (hpts)      |     |  x  |     |     |     |     |     |     |     |     |     |
| runtime averages         |  x  |     |     |     |     |     |     |     |     |  x  |  x  |
| planar average           |  x  |     |     |     |     |     |     |     |     |  x  |  x  |
| conjugate heat transfer  |     |     |     |     |     |     |     |  x  |     |     |     |
| RANS (k-tau)             |     |  x  |     |     |     |     |     |     |     |     |     |
| surfaceIntegral          |     |  x  |     |     |     |     |     |     |     |     |     |
| aero forces              |     |  x  |     |     |     |     |     |     |     |     |     |
| mesh manipulation        |  x  |     |     |     |     |     |     |     |     |     |     |
| moving mesh (ALE)        |     |     |     |     |  x  |  x  |     |     |     |     |     |
| constant flow rate       |     |  x  |     |     |     |     |     |     |     |  x  |  x  |
| overset grids (neknek)   |     |     |     |     |     |     |  x  |     |     |     |     |
| par casedata             |  x  |     |     |  x  |  x  |  x  |  x  |     |     |  x  |  x  |
| nek data exchange        |  x  |     |     |     |     |     |     |     |     |     |     |
| hpf-RT                   |  x  |     |     |  x  |     |  x  |     |     |     |  x  |     |
| avm (scalar)             |     |     |     |  x  |     |     |     |     |     |     |     |
| nek useric               |     |     |  x  |     |     |     |     |     |     |     |  x  |
| predictor-corrector iter |     |     |     |     |     |     |  x  |     |     |     |     |
| usrchk postprocessing    |     |     |  x  |     |     |     |     |     |     |     |     |
| opSEM                    |     |     |     |     |     |     |     |     |  x  |     |     |
| Q-criterion              |     |     |     |  x  |     |     |     |     |  x  |     |     |
| user checkpoint variable |     |     |     |  x  |     |     |     |     |     |     |     |
| user output              |     |     |     |  x  |     |     |     |     |     |     |     |
| wall model (WMLES)       |     |     |     |     |     |     |     |     |     |  x  |  x  |
| SGS model (Vreman)       |     |     |     |     |     |     |     |     |     |     |  x  |

### Ledgend
`GAB`: gabls1

`KTC`: ktauChannel

`LMA`: lowMach

`TPF`: turbPipe

`MVC`: mv_cyl

`HMI`: hemi

`EDN`: eddyNekNek                

`CHT`: conj_ht               

`HIT`: hit                

`TCW`: turbChannelWM

`PHW`: periodicHillWM
