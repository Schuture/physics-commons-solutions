import ShellTest

open Diagnostic.Shell
#check test_eq
#print axioms test_eq
#eval (List.range 10).map (fun i => ((sectionInput i).terms.length, valid i))
#eval matrixInput.length
#eval test
