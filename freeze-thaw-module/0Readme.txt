===============================
Thaw/Frozen Depth Calculation (unit: m)
===============================

Input: 
Daily soil temperature and date.
Soil water content.  
Soil parameters: SWC_sat, Sand, Clay, BD, fom (optional, depending on method).
Thermal properties: th, L, density.

Steps: 
1. Define thawing/freezing period
2. Compute the Thawing/Freezing Index (DDT/DDF)
3. Compute soil thermal conductivity for thawed/frozen soil (kt/kf)
4. Calculate thaw/frrozen depth


================================
Active Layer Thickness (ALT) Calculation
================================
Seasonally frozen soil: max(ThawDepth) > max(FrozenDepth)
Permafrost: max(FrozenDepth) > max(ThawDepth)

Steps:
1. Generate time series of ThawDepth and FrozenDepth.
2. Identify the intersection point (where thawing and freezing depths overlap).
3. The ALT value is the corresponding depth at this intersection.


-----------------------------------------------------------------------------
References:
Johansen, O. (1975). Thermal Conductivity of Soils.
CLM4.5 Technical Note, Section 6.3: Soil Thermal and Hydraulic Properties.
Kuryluk, B. L. & Hayashi, M. (2017). Improved Stefan Equation Correction Factors to Accommodate Sensible Heat Storage during Soil Freezing or Thawing.
Li, X. & Koike, T. (2003). Frozen soil parameterization in SiB2 and its validation  with GAME-Tibet observations.
