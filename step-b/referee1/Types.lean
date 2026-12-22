import Join
/-! Referee test: the full types, printed by Lean. -/
open QV.Continuum QV.LatticeGauge
set_option pp.funBinderTypes true
#print TimeOrdered
#print TimeOrdered.OSState
#print TimeOrdered.OSContr
#print TimeOrdered.Decay
#print TimeOrdered.var
#print Construction
#print SlabPicture
#print SlabFormula
#print BoxTest
#print expect
#print QV.LatticeGauge.Z
#print QV.LatticeGauge.wilsonAction
#print QV.LatticeGauge.plaquette
#check @Construction.osState
#check @Construction.decay_of_test
#check @Construction.mass_gap_of_test
#print axioms Construction.mass_gap_of_test
