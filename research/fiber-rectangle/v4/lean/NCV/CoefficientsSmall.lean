import NCV.Polynomial
import NCV.Certificates

namespace NCV.Tour

set_option Elab.async false
set_option maxHeartbeats 100000000
set_option maxRecDepth 10000

theorem coefficients8A :
    (List.range 9).map (eval (expansion Certificates.a8) 8) =
    [0, 8, 28, 8, -20, 0, 0, 0, -16] := by decide +kernel

theorem coefficients8B :
    (List.range 9).map (eval (expansion Certificates.b8) 8) =
    [0, 8, 28, 8, -20, 0, 0, 0, -16] := by decide +kernel

theorem coefficients8 :
    (List.range 9).map (eval (expansion Certificates.a8) 8) =
    (List.range 9).map (eval (expansion Certificates.b8) 8) :=
  coefficients8A.trans coefficients8B.symm

theorem coefficients9A :
    (List.range 10).map (eval (expansion Certificates.a9) 9) =
    [0, 9, 36, 16, -12, -32, -96, 0, 176, 256] := by decide +kernel

theorem coefficients9B :
    (List.range 10).map (eval (expansion Certificates.b9) 9) =
    [0, 9, 36, 16, -12, -32, -96, 0, 176, 256] := by decide +kernel

theorem coefficients9 :
    (List.range 10).map (eval (expansion Certificates.a9) 9) =
    (List.range 10).map (eval (expansion Certificates.b9) 9) :=
  coefficients9A.trans coefficients9B.symm

theorem coefficients10A :
    (List.range 11).map (eval (expansion Certificates.a10) 10) =
    [0, 10, 45, 64, 188, 512, 1008, 1280, 240, -1536, -2688] := by decide +kernel

theorem coefficients10B :
    (List.range 11).map (eval (expansion Certificates.b10) 10) =
    [0, 10, 45, 64, 188, 512, 1008, 1280, 240, -1536, -2688] := by decide +kernel

theorem coefficients10 :
    (List.range 11).map (eval (expansion Certificates.a10) 10) =
    (List.range 11).map (eval (expansion Certificates.b10) 10) :=
  coefficients10A.trans coefficients10B.symm

theorem coefficients11A :
    (List.range 12).map (eval (expansion Certificates.a11) 11) =
    [0, 11, 55, 106, 396, 1344, 3312, 5440, 3568, -5120, -11904, -13824] := by decide +kernel

theorem coefficients11B :
    (List.range 12).map (eval (expansion Certificates.b11) 11) =
    [0, 11, 55, 106, 396, 1344, 3312, 5440, 3568, -5120, -11904, -13824] := by decide +kernel

theorem coefficients11 :
    (List.range 12).map (eval (expansion Certificates.a11) 11) =
    (List.range 12).map (eval (expansion Certificates.b11) 11) :=
  coefficients11A.trans coefficients11B.symm

end NCV.Tour
