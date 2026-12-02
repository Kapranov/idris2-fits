module Main

import Data.FITS

-- 1. Define the Fortran-formatted ASCII column schema
obsSchema : List AsciiColDef
obsSchema =
  [ MkAsciiColDef "TARGET"   (AsciiStr 10)     Nothing
  , MkAsciiColDef "FILTER"   (AsciiStr 6)      Nothing
  , MkAsciiColDef "EXPTIME"  (AsciiFixed 8 2)  (Just "s")
  , MkAsciiColDef "AIRMASS"  (AsciiExp32 10 3) Nothing
  , MkAsciiColDef "N_FRAMES" (AsciiInt 4)      Nothing
  ]

-- 2. Populate type-checked rows matching obsSchema
obsTable : AsciiTable
obsTable = MkAsciiTable obsSchema
  [ ["M31_CORE",   "F606W", 1200.50, 1.142, 4]
  , ["M31_CORE",   "F814W",  900.00, 1.189, 3]
  , ["NGC_224_NW", "F435W", 1800.00, 1.254, 6]
  ]

-- 3. Write Primary HDU + EXTNAME = 'OBS_LOG' ASCII TABLE with Seaman-Pence checksums
main : IO ()
main = do
  let mef = MkMefFile "HST Observation Log"
              [ AsciiTableExt "OBS_LOG" 1 obsTable ]
  Right () <- writeFitsMef "obs_log_ascii.fits" mef
    | Left err => putStrLn ("Error writing ASCII TABLE: " ++ err)
  putStrLn "Wrote verified FITS ASCII TABLE to obs_log_ascii.fits!"
