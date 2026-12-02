module Main

import Data.FITS
import Data.Vect

vlaVisHdu : RandomGroupsHdu 5 6
vlaVisHdu = MkRandomGroupsHdu "3C 286" "VLA" "WIDAR" (standardUvParamDefs jd0) [3, 2, 1]
  [ MkRandomGroupItem [1.25e-7, -3.40e-7, 0.85e-7, encodeUvBaseline 1 2, jd0 + 0.01]
                      [1.42, -0.31, 1.0, 1.38, -0.29, 1.0]
  , MkRandomGroupItem [2.10e-7,  1.15e-7, 0.42e-7, encodeUvBaseline 1 3, jd0 + 0.01]
                      [0.95,  0.18, 1.0, 0.91,  0.21, 1.0]
  , MkRandomGroupItem [0.85e-7,  4.55e-7, -0.43e-7, encodeUvBaseline 2 3, jd0 + 0.02]
                      [1.12, -0.08, 1.0, 1.15, -0.05, 1.0]
  ]
  where
    jd0 : Double
    jd0 = 2461000.5

main : IO ()
main = do
  Right () <- writeRandomGroups "vla_vis.fits" vlaVisHdu
    | Left err => putStrLn ("UVFITS Write Error: " ++ err)
  putStrLn "Wrote verified UVFITS Random Groups visibility file to vla_vis.fits!"

  Right (MkAnyRandomGroupsHdu {nParams} {nData} decHdu) <- readRandomGroups "vla_vis.fits"
    | Left err => putStrLn ("UVFITS Read Error: " ++ err)
  putStrLn ("Verified vla_vis.fits: target=" ++ decHdu.object
         ++ ", groups=" ++ show (length decHdu.groups)
         ++ ", nParams=" ++ show nParams ++ ", nData=" ++ show nData)
