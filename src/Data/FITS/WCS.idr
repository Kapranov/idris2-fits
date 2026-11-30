module Data.FITS.WCS

import Data.List
import Data.Maybe
import Data.FITS.Types

------------------------------------------------------------------------
-- 1. Smart ICRS TAN & TAN-SIP WCS Constructors
------------------------------------------------------------------------

public export
icrsTanWcs : (crpix1, crpix2, raDeg, decDeg, pixelScaleDeg : Double) -> Wcs2D
icrsTanWcs px py ra dec scale = MkWcs2D
  { ctype1    = "RA---TAN"
  , ctype2    = "DEC--TAN"
  , crpix1    = px
  , crpix2    = py
  , crval1    = ra
  , crval2    = dec
  , transform = CdeltScale (negate (abs scale)) (abs scale)
  , cunit1    = "deg"
  , cunit2    = "deg"
  , radesys   = "ICRS"
  , equinox   = 2000.0
  , sip       = Nothing
  }

public export
icrsTanRotatedWcs : (crpix1, crpix2, raDeg, decDeg, pixelScaleDeg, paDeg : Double) -> Wcs2D
icrsTanRotatedWcs px py ra dec scale paDeg =
  let s     = abs scale
      theta = paDeg * (pi / 180.0)
      cosT  = cos theta
      sinT  = sin theta
  in MkWcs2D
       { ctype1    = "RA---TAN"
       , ctype2    = "DEC--TAN"
       , crpix1    = px
       , crpix2    = py
       , crval1    = ra
       , crval2    = dec
       , transform = CdMatrix (negate (s * cosT)) (s * sinT) (s * sinT) (s * cosT)
       , cunit1    = "deg"
       , cunit2    = "deg"
       , radesys   = "ICRS"
       , equinox   = 2000.0
       , sip       = Nothing
       }

public export
icrsTanSipWcs : (crpix1, crpix2, raDeg, decDeg, pixelScaleDeg, paDeg : Double)
             -> SipCoeffs
             -> Wcs2D
icrsTanSipWcs px py ra dec scale paDeg sipCoeffs =
  let s     = abs scale
      theta = paDeg * (pi / 180.0)
      cosT  = cos theta
      sinT  = sin theta
  in MkWcs2D
       { ctype1    = "RA---TAN-SIP"
       , ctype2    = "DEC--TAN-SIP"
       , crpix1    = px
       , crpix2    = py
       , crval1    = ra
       , crval2    = dec
       , transform = CdMatrix (negate (s * cosT)) (s * sinT) (s * sinT) (s * cosT)
       , cunit1    = "deg"
       , cunit2    = "deg"
       , radesys   = "ICRS"
       , equinox   = 2000.0
       , sip       = Just sipCoeffs
       }

------------------------------------------------------------------------
-- 2. Trigonometric & Matrix Helpers
------------------------------------------------------------------------

degToRad : Double -> Double
degToRad d = d * (pi / 180.0)

radToDeg : Double -> Double
radToDeg r = r * (180.0 / pi)

atan2 : Double -> Double -> Double
atan2 y x =
  if x > 0.0
    then atan (y / x)
    else if x < 0.0 && y >= 0.0
      then atan (y / x) + pi
      else if x < 0.0 && y < 0.0
        then atan (y / x) - pi
        else if x == 0.0 && y > 0.0
          then pi / 2.0
          else if x == 0.0 && y < 0.0
            then negate (pi / 2.0)
            else 0.0

wrapRaDeg : Double -> Double
wrapRaDeg ra =
  let turns   = floor (ra / 360.0)
      wrapped = ra - turns * 360.0
  in if wrapped < 0.0 then wrapped + 360.0 else wrapped

effectiveCd : WcsTransform -> (Double, Double, Double, Double)
effectiveCd (CdeltScale d1 d2)         = (d1, 0.0, 0.0, d2)
effectiveCd (CdMatrix c11 c12 c21 c22) = (c11, c12, c21, c22)

invertCd : (Double, Double, Double, Double) -> Maybe (Double, Double, Double, Double)
invertCd (c11, c12, c21, c22) =
  let det = c11 * c22 - c12 * c21
  in if abs det < 1.0e-30
       then Nothing
       else Just (c22 / det, negate c12 / det, negate c21 / det, c11 / det)

------------------------------------------------------------------------
-- 3. SIP Distortion Polynomial Evaluation & Newton-Raphson Inversion
------------------------------------------------------------------------

natPow : Double -> Nat -> Double
natPow _ Z     = 1.0
natPow x (S k) = x * natPow x k

evalSipPoly : List (Nat, Nat, Double) -> Double -> Double -> Double
evalSipPoly [] _ _ = 0.0
evalSipPoly ((p, q, coeff) :: rest) u v =
  coeff * natPow u p * natPow v q + evalSipPoly rest u v

evalSipDerivU : List (Nat, Nat, Double) -> Double -> Double -> Double
evalSipDerivU [] _ _ = 0.0
evalSipDerivU ((Z, _, _) :: rest) u v = evalSipDerivU rest u v
evalSipDerivU ((S p', q, coeff) :: rest) u v =
  coeff * cast (S p') * natPow u p' * natPow v q + evalSipDerivU rest u v

evalSipDerivV : List (Nat, Nat, Double) -> Double -> Double -> Double
evalSipDerivV [] _ _ = 0.0
evalSipDerivV ((_, Z, _) :: rest) u v = evalSipDerivV rest u v
evalSipDerivV ((p, S q', coeff) :: rest) u v =
  coeff * natPow u p * cast (S q') * natPow v q' + evalSipDerivV rest u v

forwardSip : Maybe SipCoeffs -> (Double, Double) -> (Double, Double)
forwardSip Nothing (u, v) = (u, v)
forwardSip (Just s) (u, v) =
  (u + evalSipPoly s.aTerms u v, v + evalSipPoly s.bTerms u v)

newtonInvertSip : SipCoeffs -> (Double, Double) -> (Double, Double)
newtonInvertSip s (uPrime, vPrime) = go 8 uPrime vPrime
  where
    go : Nat -> Double -> Double -> (Double, Double)
    go Z u v = (u, v)
    go (S k) u v =
      let fu  = u + evalSipPoly s.aTerms u v - uPrime
          fv  = v + evalSipPoly s.bTerms u v - vPrime
          j11 = 1.0 + evalSipDerivU s.aTerms u v
          j12 = evalSipDerivV s.aTerms u v
          j21 = evalSipDerivU s.bTerms u v
          j22 = 1.0 + evalSipDerivV s.bTerms u v
          det = j11 * j22 - j12 * j21
      in if abs det < 1.0e-20
           then (u, v)
           else
             let du = (j22 * fu - j12 * fv) / det
                 dv = (negate j21 * fu + j11 * fv) / det
                 uNext = u - du
                 vNext = v - dv
             in if abs du < 1.0e-12 && abs dv < 1.0e-12
                  then (uNext, vNext)
                  else go k uNext vNext

inverseSip : Maybe SipCoeffs -> (Double, Double) -> (Double, Double)
inverseSip Nothing (uPrime, vPrime) = (uPrime, vPrime)
inverseSip (Just s) (uPrime, vPrime) =
  let uInit = if s.apOrder > 0 then uPrime + evalSipPoly s.apTerms uPrime vPrime else uPrime
      vInit = if s.bpOrder > 0 then vPrime + evalSipPoly s.bpTerms uPrime vPrime else vPrime
  in newtonInvertSip s (uPrime, vPrime)

------------------------------------------------------------------------
-- 4. Forward (pixelToWorld) & Inverse (worldToPixel) Celestial Projections
------------------------------------------------------------------------

-- Convert 0-based image pixel (x0, y0) to sky coordinates (RA, Dec) in degrees
public export
pixelToWorld : Wcs2D -> (Double, Double) -> (Double, Double)
pixelToWorld w (x0, y0) =
  let u = (x0 + 1.0) - w.crpix1
      v = (y0 + 1.0) - w.crpix2
      (up, vp) = forwardSip w.sip (u, v)
      (cd11, cd12, cd21, cd22) = effectiveCd w.transform
      xi     = degToRad (cd11 * up + cd12 * vp)
      eta    = degToRad (cd21 * up + cd22 * vp)
      alpha0 = degToRad w.crval1
      delta0 = degToRad w.crval2
      denom  = cos delta0 - eta * sin delta0
      raRad  = alpha0 + atan2 xi denom
      decRad = atan2 (sin delta0 + eta * cos delta0) (sqrt (denom * denom + xi * xi))
  in (wrapRaDeg (radToDeg raRad), radToDeg decRad)

-- Convert sky coordinates (RA, Dec) in degrees back to 0-based image pixel (x0, y0)
public export
worldToPixel : Wcs2D -> (Double, Double) -> Maybe (Double, Double)
worldToPixel w (raDeg, decDeg) = do
  (inv11, inv12, inv21, inv22) <- invertCd (effectiveCd w.transform)
  let alpha  = degToRad raDeg
      delta  = degToRad decDeg
      alpha0 = degToRad w.crval1
      delta0 = degToRad w.crval2
      dAlpha = alpha - alpha0
      cosDec = cos delta
      sinDec = sin delta
      cosD0  = cos delta0
      sinD0  = sin delta0
      cosDA  = cos dAlpha
      sinDA  = sin dAlpha
      cosC   = sinD0 * sinDec + cosD0 * cosDec * cosDA
  if cosC <= 1.0e-12
    then Nothing
    else do
      let xiDeg  = radToDeg ((cosDec * sinDA) / cosC)
          etaDeg = radToDeg ((cosD0 * sinDec - sinD0 * cosDec * cosDA) / cosC)
          up     = inv11 * xiDeg + inv12 * etaDeg
          vp     = inv21 * xiDeg + inv22 * etaDeg
          (u, v) = inverseSip w.sip (up, vp)
      pure (u + w.crpix1 - 1.0, v + w.crpix2 - 1.0)

------------------------------------------------------------------------
-- 5. Celestial Frame Transformations: ICRS <-> Galactic <-> Ecliptic
------------------------------------------------------------------------

-- Normalize any longitude angle in degrees into [0, 360)
public export
wrapLonDeg : Double -> Double
wrapLonDeg = wrapRaDeg

-- Clamp cosine/sine argument into [-1, 1] before asin
clampUnit : Double -> Double
clampUnit x = if x > 1.0 then 1.0 else if x < -1.0 then -1.0 else x

-- Convert spherical (lonDeg, latDeg) to 3D unit Cartesian vector (x, y, z)
sphericalToUnitVec : (Double, Double) -> (Double, Double, Double)
sphericalToUnitVec (lonDeg, latDeg) =
  let lon = degToRad lonDeg
      lat = degToRad latDeg
      cosLat = cos lat
  in (cosLat * cos lon, cosLat * sin lon, sin lat)

-- Convert 3D unit Cartesian vector (x, y, z) back to spherical (lonDeg [0,360), latDeg [-90,90])
unitVecToSpherical : (Double, Double, Double) -> (Double, Double)
unitVecToSpherical (x, y, z) =
  let lon = wrapLonDeg (radToDeg (atan2 y x))
      lat = radToDeg (asin (clampUnit z))
  in (lon, lat)

-- Multiply a 3x3 rotation matrix by a 3-vector
mulMatVec3 : ((Double, Double, Double), (Double, Double, Double), (Double, Double, Double))
          -> (Double, Double, Double)
          -> (Double, Double, Double)
mulMatVec3 ((r11, r12, r13), (r21, r22, r23), (r31, r32, r33)) (x, y, z) =
  ( r11 * x + r12 * y + r13 * z
  , r21 * x + r22 * y + r23 * z
  , r31 * x + r32 * y + r33 * z
  )

-- Transpose a 3x3 orthogonal rotation matrix (exact inverse)
transposeMat3 : ((Double, Double, Double), (Double, Double, Double), (Double, Double, Double))
             -> ((Double, Double, Double), (Double, Double, Double), (Double, Double, Double))
transposeMat3 ((r11, r12, r13), (r21, r22, r23), (r31, r32, r33)) =
  ( (r11, r21, r31)
  , (r12, r22, r32)
  , (r13, r23, r33)
  )

-- IAU J2000 / ICRS -> Galactic rotation matrix
-- Derived from NGP = (192.8594812065348 deg, +27.12825118085622 deg), l_NCP = 122.9319185680026 deg
icrsToGalacticMat : ((Double, Double, Double), (Double, Double, Double), (Double, Double, Double))
icrsToGalacticMat =
  let alphaG = degToRad 192.8594812065348
      deltaG = degToRad 27.12825118085622
      lNcp   = degToRad 122.9319185680026
      sinA   = sin alphaG
      cosA   = cos alphaG
      sinD   = sin deltaG
      cosD   = cos deltaG
      sinL   = sin lNcp
      cosL   = cos lNcp
      r11 = negate sinA * sinL - cosA * sinD * cosL
      r12 = cosA * sinL - sinA * sinD * cosL
      r13 = cosD * cosL
      r21 = negate sinA * cosL + cosA * sinD * sinL
      r22 = cosA * cosL + sinA * sinD * sinL
      r23 = negate cosD * sinL
      r31 = cosA * cosD
      r32 = sinA * cosD
      r33 = sinD
  in ((r11, r12, r13), (r21, r22, r23), (r31, r32, r33))

-- J2000 Mean Obliquity of the Ecliptic: eps0 = 23 deg 26' 21.448" = 23.43929111111111 deg
j2000ObliquityRad : Double
j2000ObliquityRad = degToRad 23.43929111111111

-- ICRS (Equatorial J2000) -> Mean Ecliptic J2000 rotation matrix (rotation about X-axis by +eps0)
icrsToEclipticMat : ((Double, Double, Double), (Double, Double, Double), (Double, Double, Double))
icrsToEclipticMat =
  let cosE = cos j2000ObliquityRad
      sinE = sin j2000ObliquityRad
  in ( (1.0, 0.0,         0.0)
     , (0.0, cosE,        sinE)
     , (0.0, negate sinE, cosE)
     )

-- Convert ICRS (RA, Dec) in degrees to Galactic (l, b) in degrees
public export
icrsToGalactic : (Double, Double) -> (Double, Double)
icrsToGalactic radec =
  unitVecToSpherical (mulMatVec3 icrsToGalacticMat (sphericalToUnitVec radec))

-- Convert Galactic (l, b) in degrees to ICRS (RA, Dec) in degrees
public export
galacticToIcrs : (Double, Double) -> (Double, Double)
galacticToIcrs lb =
  unitVecToSpherical (mulMatVec3 (transposeMat3 icrsToGalacticMat) (sphericalToUnitVec lb))

-- Convert ICRS (RA, Dec) in degrees to J2000 Ecliptic (lambda, beta) in degrees
public export
icrsToEcliptic : (Double, Double) -> (Double, Double)
icrsToEcliptic radec =
  unitVecToSpherical (mulMatVec3 icrsToEclipticMat (sphericalToUnitVec radec))

-- Convert J2000 Ecliptic (lambda, beta) in degrees to ICRS (RA, Dec) in degrees
public export
eclipticToIcrs : (Double, Double) -> (Double, Double)
eclipticToIcrs lamBeta =
  unitVecToSpherical (mulMatVec3 (transposeMat3 icrsToEclipticMat) (sphericalToUnitVec lamBeta))

-- Convert Galactic (l, b) in degrees to J2000 Ecliptic (lambda, beta) in degrees
public export
galacticToEcliptic : (Double, Double) -> (Double, Double)
galacticToEcliptic = icrsToEcliptic . galacticToIcrs

-- Convert J2000 Ecliptic (lambda, beta) in degrees to Galactic (l, b) in degrees
public export
eclipticToGalactic : (Double, Double) -> (Double, Double)
eclipticToGalactic = icrsToGalactic . eclipticToIcrs

------------------------------------------------------------------------
-- 6. Galactic & Ecliptic FITS WCS Constructors & Pixel Helpers
------------------------------------------------------------------------

-- Create a FITS TAN WCS in Galactic coordinates (GLON-TAN, GLAT-TAN)
public export
galacticTanWcs : (crpix1, crpix2, lDeg, bDeg, pixelScaleDeg : Double) -> Wcs2D
galacticTanWcs px py l b scale = MkWcs2D
  { ctype1    = "GLON-TAN"
  , ctype2    = "GLAT-TAN"
  , crpix1    = px
  , crpix2    = py
  , crval1    = l
  , crval2    = b
  , transform = CdeltScale (negate (abs scale)) (abs scale)
  , cunit1    = "deg"
  , cunit2    = "deg"
  , radesys   = "ICRS"
  , equinox   = 2000.0
  , sip       = Nothing
  }

-- Create a FITS TAN WCS in Ecliptic coordinates (ELON-TAN, ELAT-TAN)
public export
eclipticTanWcs : (crpix1, crpix2, lambdaDeg, betaDeg, pixelScaleDeg : Double) -> Wcs2D
eclipticTanWcs px py lam beta scale = MkWcs2D
  { ctype1    = "ELON-TAN"
  , ctype2    = "ELAT-TAN"
  , crpix1    = px
  , crpix2    = py
  , crval1    = lam
  , crval2    = beta
  , transform = CdeltScale (negate (abs scale)) (abs scale)
  , cunit1    = "deg"
  , cunit2    = "deg"
  , radesys   = "ICRS"
  , equinox   = 2000.0
  , sip       = Nothing
  }

-- Convert 0-based pixel (x0, y0) of an ICRS WCS directly to Galactic (l, b) in degrees
public export
pixelToGalactic : Wcs2D -> (Double, Double) -> (Double, Double)
pixelToGalactic w px = icrsToGalactic (pixelToWorld w px)

-- Convert 0-based pixel (x0, y0) of an ICRS WCS directly to Ecliptic (lambda, beta) in degrees
public export
pixelToEcliptic : Wcs2D -> (Double, Double) -> (Double, Double)
pixelToEcliptic w px = icrsToEcliptic (pixelToWorld w px)
