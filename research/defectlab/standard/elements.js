/* Approximate ambient elemental lattice parameters (angstroms), conventional
 * cubic a or hexagonal a,c. Initialization only, not potential equilibria.
 * Curated approximate handbook values; no entry for unsupported/uncertain phases.
 */
const DLReferenceElements = Object.freeze({
 FCC:{Al:[4.0495],Ca:[5.588],Ni:[3.524],Cu:[3.615],Sr:[6.085],Rh:[3.803],Pd:[3.890],Ag:[4.086],Ir:[3.839],Pt:[3.924],Au:[4.078],Pb:[4.950],Th:[5.084],Ce:[5.161],Yb:[5.485],Ac:[5.31]},
 BCC:{Li:[3.51],Na:[4.29],K:[5.328],V:[3.027],Cr:[2.885],Fe:[2.866],Rb:[5.585],Nb:[3.300],Mo:[3.147],Cs:[6.05],Ba:[5.025],Eu:[4.582],Ta:[3.306],W:[3.165]},
 HCP:{Be:[2.286,3.584],Mg:[3.209,5.211],Sc:[3.309,5.273],Ti:[2.951,4.684],Co:[2.507,4.069],Zn:[2.665,4.947],Y:[3.648,5.731],Zr:[3.232,5.147],Tc:[2.735,4.388],Ru:[2.706,4.282],Cd:[2.979,5.618],Gd:[3.636,5.783],Tb:[3.601,5.694],Dy:[3.591,5.650],Ho:[3.577,5.618],Er:[3.559,5.585],Tm:[3.538,5.555],Lu:[3.505,5.549],Hf:[3.195,5.051],Re:[2.761,4.458],Os:[2.734,4.319],Tl:[3.456,5.525]}
});
