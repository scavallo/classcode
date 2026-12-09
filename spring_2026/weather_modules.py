#!/usr/bin/python

import numpy as np
from scipy import ndimage
from pstats import *
from numpy import trapz,linspace,logspace,log,log10
from mstats import *
import os, datetime

Cp = 1004.5;
Cv = 717.5;
Rd = 287.04;
Rv = 461.6;
RvRd = Rv / Rd;
g = 9.81;
L = 2.50e6;
Lf = 3.34*10**5;
Talt = 288.1500;
Tfrez = 273.1500;
To = 300;
Po = 101325;
Pr = 1000.;
lapsesta = 6.5 / 1000;
kappa = Rd / Cp;
epsil = Rd/Rv;
pi = 3.14159265;
pid = pi/180;
R_earth = 6371200;
omeg_e = (2*pi) / (24*3600);
eo = 6.11;
missval = -9999;
eps = 2.2204e-16

def temp_to_theta(temp, pres):
    ''' Compute potential temperature '''
    ''' '''
    ''' theta: Input potential temperature (K) '''
    ''' pres:  Input pressure (Pa)'''
    ''' temp:  Output temperature (K)'''
    return temp * (100000. / pres) ** 0.286

def theta_to_temp(theta, pres):
    ''' Compute temperature '''
    ''' '''
    ''' temp:  Input temperature (K)'''
    ''' pres:  Input pressure (Pa)'''
    ''' theta: Output potential temperature (K)'''
    return theta * (pres / 100000.) ** 0.286

def td_to_mixrat(tdew, pres):
    ''' Convert from dewpoint temperature to water vapor mixing ratio '''
    ''' '''
    ''' tdew:   Input dewpoint temperature (K)'''
    ''' pres:   Input pressure (Pa)'''
    ''' mixrat: Output water vapor mixing ratio (kg/kg)'''
    pres = pres/100
    mixrat = eo / (pres * RvRd)  * np.exp( (L/Rv)*((1/Tfrez) - (1 / tdew) ) )
    return mixrat

def mixrat_to_td(qvap, pres):
    ''' Convert from water vapor mixing ratio to dewpoint temperature '''
    ''' '''
    ''' qvap: Input water vapor mixing ratio (kg/kg)'''
    ''' pres: Input pressure (Pa)'''
    ''' tdew: Output dewpoint temperature (K)'''
    pres = pres/100
    evap = qvap * pres * RvRd;
    tdew = 1/((1/Tfrez) - (Rv/L)*np.log(evap/eo))
    return tdew

def spechum_to_td(spechum, pres):
    ''' Convert from water vapor mixing ratio to dewpoint temperature '''
    ''' '''
    ''' spechum: Input specific humidity in (kg/kg)'''
    ''' pres: Input pressure (Pa)'''
    ''' tdew: Output dewpoint temperature (K)'''
    qvap = (spechum/(1-spechum))
    
    pres = pres/100
    evap = qvap * pres * RvRd;
    tdew = 1/((1/Tfrez) - (Rv/L)*np.log(evap/eo))
    return tdew

def relh_to_spechum(temperature,relh,pres):
    ''' Convert from relative humidity to specific humidity
    
    temperature: Input temperature (K)
    relh: Input relative humidity (fraction)
    pres: Input pressure (Pa)

    spechum: Output specific humidity in (kg/kg)
    '''
    
    satvap = claus_clap(temperature)
    vap_pres = satvap*relh 
    spechum = (epsil*vap_pres)/(pres - (1.-epsil)*vap_pres)
    return spechum

def spechum_to_relh(temperature,pres,spechum):
    ''' Convert from specific humidity to relative humidity 
    
    temperature: Input temperature (K)
    pres: Input pressure (Pa)
    spechum: Input specific humidity in (kg/kg)
    
    relh: Output relative humidity (fraction)
    '''
    
    satvap = claus_clap(temperature)
    ws = (epsil*satvap)/(pres-satvap)
    relh = spechum/((1-spechum)*ws)
    
    return relh
    
def claus_clap(temp):
    ''' Compute saturation vapor pressure '''
    ''' '''
    ''' temp: Input temperature (K)  '''
    ''' esat: Output satuation vapor pressure (Pa)'''
    esat = (eo * np.exp( (L / Rv) * ( 1.0/Tfrez - 1/temp) ) ) * 100.
    return esat

def claus_clap_ice(temp):
    ''' Compute saturation vapor pressure over ice '''
    ''' '''
    ''' es:  Input satuation vapor pressure of liquid (Pa)'''    
    ''' temp: Input temperature (K) '''
    ''' esi: Output satuation vapor pressure of ice (Pa)'''

    a = 273.16 / temp
    exponent = -9.09718 * (a - 1.) - 3.56654 * np.log10(a) + 0.876793 * (1. - 1./a) + np.log10(6.1071)
    esi = 10**exponent
    esi = esi*100
    
    return esi

def sat_vap(temp):
    ''' Compute saturation vapor pressure '''
    ''' '''
    ''' temp: Input temperature (K)  '''
    ''' esat: Output satuation vapor pressure (Pa)'''
    ''' '''
    ''' Updated from claus_clap(temp) to account for phase automatically '''
    
    [iinds] = np.where(temp<273.15)
    [linds] = np.where(temp>=273.15)
    esat =  np.zeros_like(temp).astype('f')
    
    nice = len(iinds)
    nliq = len(linds)

    
    tempc = temp - 273.15    
    if nliq > 1:
        esat[linds] = 6.112*np.exp(17.67*tempc[linds]/(tempc[linds]+243.12))*100.
    else:
        if nliq > 0:
            esat = 6.112*np.exp(17.67*tempc/(tempc+243.12))*100.
    if nice > 1:
        esat[iinds] = 6.112*np.exp(22.46*tempc[iinds]/(tempc[iinds]+272.62))*100.
    else:
        if nice > 0:
            esat = 6.112*np.exp(22.46*tempc/(tempc+272.62))*100. 
    #esat = (eo * np.exp( (L / Rv) * ( 1.0/Tfrez - 1/temp) ) ) * 100.
    return esat

def moist_lapse(ws, temp):
    ''' Compute moist adiabatic lapse rate '''
    ''' '''
    ''' ws:   Input saturation mixing ratio (kg kg-1)  '''
    ''' temp: Input air temperature (K)'''
    ''' '''
    ''' moist_lapse: Output moist adiabatic lapse rate '''
    
    moist_lapse =  (g/Cp)*(( (1.0 + (L*ws)/(Rd*temp))) / (1.0 + (ws*(L**2.0)/(Cp*Rv*temp**2.0)) ) )
    return moist_lapse


def satur_mix_ratio(es, pres):
    ''' Compute saturation mixing ratio '''
    ''' '''
    ''' es:   Input saturation vapor pressure (Pa)  '''
    ''' pres: Input air pressure (Pa)'''
    ''' '''
    ''' ws: Output saturation mixing ratio '''
    
    ws = 0.622 * ( es / (pres - es) )
    return ws

def satur_spechum(es, pres):
    ''' Compute saturation specific humidity '''
    ''' '''
    ''' es:   Input saturation vapor pressure (Pa)  '''
    ''' pres: Input air pressure (Pa)'''
    ''' '''
    ''' qvs: Output saturation specific humidity'''
    
    qvs = (epsil * es) / ( pres - (1.0 - epsil)*es) 
    return qvs

def VirtualTempFromMixR(tempk,mixr):
    """Virtual Temperature

    INPUTS:
    tempk: Temperature (K)
    mixr: Mixing Ratio (kg/kg)

    OUTPUTS:
    tempv: Virtual temperature (K)
    """

    return tempk*(1.0+0.6*mixr)

def Latentc(tempk):
    """Latent heat of condensation (vapourisation)

    INPUTS:
    tempk (K)

    OUTPUTS:
    L_w (J/kg)

    SOURCE:
    http://en.wikipedia.org/wiki/Latent_heat#Latent_heat_for_condensation_of_water
    """
    tempc = tempk - 273.15
    return 1000*(2500.8 - 2.36*tempc + 0.0016*tempc**2 - 0.00006*tempc**3)

def total_col(infld, pres, temp, hght):
    ''' Compute column integrated value of infld '''
    ''' '''
    ''' infld:  Input 3D field to column integrate  '''
    ''' hght:  Input 3D geopotential height field (m)  '''
    ''' temp:  Input 3D temperature field (K)  '''
    ''' pres: Input 3D air pressure (Pa)'''
    ''' '''
    ''' tcol: Output total column integrated value '''
    
    [iz,iy,ix] = np.shape(infld)
    density = pres/(287*temp)
    
    tmp = pres[0,:,:].squeeze()
    
    coltot = np.zeros_like(tmp).astype('f')
    for jj in range(0,iy):      
       for ii in range(0,ix):              
           colnow = infld[:,jj,ii]*density[:,jj,ii]
           hghtnow = hght[:,jj,ii].squeeze()
           coltot[jj,ii] = trapz(colnow[::-1],hghtnow[::-1])          

    return coltot    

def GammaW(tempk,pres,e=None):
    """Function to calculate the moist adiabatic lapse rate (deg K/Pa) based
    on the temperature, pressure, and rh of the environment.

    INPUTS:
    tempk (K)
    pres (Pa)
    RH (%)

    RETURNS:
    GammaW: The moist adiabatic lapse rate (Dec K/Pa)
    """
    
    es=sat_vap(tempk)    
    ws=satur_mix_ratio(es,pres)
    

    if e is None:
        # assume saturated
        e=es
    
    w = satur_mix_ratio(e, pres)
    
    tempv=VirtualTempFromMixR(tempk,w)
    latent=Latentc(tempk)

    A=1.0+latent*ws/(Rd*tempk)
    B=1.0+epsil*latent*latent*ws/(Cp*Rd*tempk*tempk)
    Rho=pres/(Rd*tempv)
    Gamma=(A/B)/(Cp*Rho)
    return Gamma

def dry_parcel_ascent(startpp,starttk,starttdewk,nsteps=101):
    from numpy import interp
    #--------------------------------------------------------------------
    # Lift a parcel dry adiabatically from startp to LCL.
    #
    # Inputs:
    #     startp: Pressure of parcel to lift in Pa
    #     startt: Temperature of parcel at startp in K
    #     starttdew: Dewpoint temperature of parcel at startp in K
    #
    # Returns:
    #     presdry, tempdry: pressure (Pa) and temperature (K) along dry adiabatic ascent of parcel 
    #     tempiso is in K
    #     T_lcl, P_lcl: Temperature and pressure at LCL
    #--------------------------------------------------------------------

    assert starttdewk<=starttk
    
    
    startt = starttk - 273.15
    starttdew = starttdewk - 273.15
    startp = startpp/100.

    if starttdew==startt:
        return np.array([startp]),np.array([startt]),np.array([starttdew]),

    #Pres=np.linspace(startp,600)
    Pres=logspace(log10(startp),log10(600),nsteps)
    
    # Lift the dry parcel    
    T_dry=((starttk)*(Pres/startp)**(Rd/Cp))-273.15    

    # Mixing ratio isopleth  
    starte= sat_vap(starttdewk)  
    startw = satur_mix_ratio(starte, startpp)    
    #if starttdew < 0:
    #    starte = 6.112*np.exp(22.46*startt/(startt+272.62))*100.
    #else:
    #    starte = 6.112*np.exp(17.67*startt/(startt+243.12))*100.
    
    #startw=MixRatio(starte,startp*100)
    #startw = epsil*starte/((startp*100.)-starte)
    ee=Pres*startw/(.622+startw)    
    T_iso=243.5/(17.67/np.log(ee/6.112)-1.0)
   
    
    # Solve for the intersection of these lines (LCL).
    # interp requires the x argument (argument 2)
    # to be ascending in order!
    P_lcl=interp(0,T_iso-T_dry,Pres)    
    T_lcl=interp(P_lcl,Pres[::-1],T_dry[::-1])

    presdry=np.linspace(startp,P_lcl)
    tempdry=interp(presdry,Pres[::-1],T_dry[::-1])
    tempiso=interp(presdry,Pres[::-1],T_iso[::-1])
    
    return presdry*100.,tempdry+273.15,tempiso+273.15, T_lcl+273.15, P_lcl*100.

def moist_ascent(startpp,starttk,ptop=100,nsteps=501):
    #--------------------------------------------------------------------
    # Lift a parcel moist adiabatically from startp to endp.
    # Init temp is startt in Kelvin, pressure levels are in Pa    
    #--------------------------------------------------------------------
    
    startp = startpp/100. # convert to hPa
    startt = starttk - 273.15 # convert to deg C
    
    #preswet=np.linspace(startp,ptop,101) 
    preswet=logspace(log10(startp),log10(ptop),nsteps)
    
    temp=startt
    tempwet=np.zeros(preswet.shape);tempwet[0]=startt
    for ii in range(preswet.shape[0]-1):
        delp=preswet[ii]-preswet[ii+1]
        temp=temp-100.*delp*GammaW(temp+273.15,(preswet[ii]-delp/2)*100.)
        tempwet[ii+1]=temp

    return preswet*100.,tempwet+273.15

def thetae(thta, temp, qv):
    ''' Compute equivalent potential temperature '''
    ''' '''
    ''' thta:   Input potential temperature of column (K) '''
    ''' temp:   Input temperature (K) at LCL '''
    ''' qv:     Input mixing ratio of column (kg kg-1)'''
    ''' thetae: Output equivalent potential temperature (K)'''
    thout = thta * np.exp( (L * qv) / (Cp * temp) )
    return thout

def w_to_omega(w,pres,tempk):
    ''' Compute vertical velocity on isobaric surfaces '''
    ''' '''
    ''' w:   Input vertical velocity (m s-1) '''
    ''' pres:   Input half level pressures (full field) in Pa '''
    ''' tempk:   Input temperature (K) '''

    omeg = -((pres*g) / (Rd*tempk)) * w
    return omeg

def calc_gradient(fldin, dx, dy, dz):
    '''
    Computes the horizontal gradient of any scalar given a constant
    grid spacing in the x, y, and z directions.

    fldin: Input scalar
    dx: Input x grid spacing (must be single value)
    dy: Input y grid spacing (must be single value)
    dz: Input z grid spacing (must be single value)
    '''
    dfdx, dfdy, dfdz = np.gradient(fldin, dx, dy, dz)
    return dfdx, dfdy, dfdz

def latlon_to_dlatdlon(lats,lons):
    """
    Return arrays with the spacing between latitude and longitudes

    The gradients are computed using central differences in the interior
    and first differences at the boundaries. The returned gradient hence has
    the same shape as the input array.

    Parameters
    ----------
    lats : vector of latitudes in degrees
    lons : vector of longitudes in degrees

    Returns
    -------
    dlat : array with differences in latitudes between grid points with size (lats,lons)
    dlon : array with differences in longitudes between grid points with size (lats,lons)

    Examples
    --------
    dlat,dlon = latlon_to_dlatdlon(lats,lons)

    """

    nlat = len(lats)
    nlon = len(lons)
    latarr = np.zeros((nlat,nlon))
    lonarr = np.zeros((nlat,nlon))
    dlatarr = np.zeros((nlat,nlon))
    dlonarr = np.zeros((nlat,nlon))


    for jj in range(0,nlat):
       for ii in range(0,nlon):
          latarr[jj,ii] = lats[jj]
          lonarr[jj,ii] = lons[ii]


    latrad = latarr*(pi/180)

    # use central differences on interior and first differences on endpoints

    otype = latarr.dtype.char
    if otype not in ['f', 'd', 'F', 'D']:
        otype = 'd'

    dlats = np.zeros_like(lats).astype(otype)
    dlats[1:-1] = (lats[2:] - lats[:-2])
    dlats[0] = (lats[1] - lats[0])
    dlats[-1] = (dlats[-2] - dlats[-1])

    dlons = np.zeros_like(lons).astype(otype)
    dlons[1:-1] = (lons[2:] - lons[:-2])
    dlons[0] = (lons[1] - lons[0])
    dlons[-1] = (dlons[-2] - dlons[-1])

    # Since we differenced in the reverse direction, change the sign
    dlats = -1*dlats

    for jj in range(0,nlat):
       for ii in range(0,nlon):
          dlonarr[jj,ii] = dlons[ii]
          dlatarr[jj,ii] = dlats[jj]


    return dlatarr, dlonarr

def gradient_cartesian(f, *varargs):
    """
    Return the gradient of an N-dimensional array on an evenly spaced grid.

    The gradient is computed using central differences in the interior
    and first differences at the boundaries. The returned gradient hence has
    the same shape as the input array.

    Parameters
    ----------
    f : N-dimensional array containing samples of a scalar function.
        If 2-D, must be ordered as f(y,x)
    If 3-D, must be ordered as f(z,y,x) or f(p,y,x)
    `*varargs` : scalars
          0, 1, or N scalars specifying the sample distances in each direction,
          that is: `dz`, `dy`, `dx`, ... The default distance is 1.

      If a vector is specified as the first argument of three, then the difference
         of this vector will be taken here.


    Returns
    -------
    g : ndarray
      N arrays of the same shape as `f` giving the derivative of `f` with
      respect to each dimension.

    Examples
    --------
    fldin = temperature(pressure,y,x)
    levs = pressure vector
    dy = scalar or array of grid spacing in y direction
    dx = scalar or vector of grid spacing in x direction
    >>> dfdz, dfdy = gradient_cartesian(fldin, dy, dx)
    >>> dfdz, dfdy, dfdx = gradient_cartesian(fldin, dz, dy, dx)
    >>> dfdp, dfdy, dfdx = gradient_cartesian(fldin, levs, dy, dx)
    
    
    Steven Cavallo
    University of Oklahoma
    July 2015
    """
    N = len(f.shape)  # number of dimensions
    n = len(varargs)
    argsin = list(varargs)

    if N != n:
       raise SyntaxError("dimensions of input array must match the number of remaining arguments")

    df = np.gradient(f)

    if n == 1:
        dy = argsin[0]
        dfdy = df[0]
    elif n == 2:
        dy = argsin[0]
        dx = argsin[1]
        dfdy = df[0]
        dfdx = df[1]
    elif n == 3:
        levs = argsin[0]
        dy = argsin[1]
        dx = argsin[2]
        dfdz = df[0]
        dfdy = df[1]
        dfdx = df[2]
    else:
        raise SyntaxError(
                "invalid number of arguments")

    otype = f.dtype.char
    if otype not in ['f', 'd', 'F', 'D']:
        otype = 'd'


    try:
       M = len(dx.shape)
    except:
       M = 1
    dyarr = np.zeros_like(f).astype(otype)
    dxarr = np.zeros_like(f).astype(otype)
    if M == 1:
       dyarr[:] = dy
       dxarr[:] = dx
       if N == 1:
          ny = np.shape(f)
       elif N == 2:
          ny, nx = np.shape(f)
       else:
          nz, ny, nx = np.shape(f)

    else:
       if N == 1:
          ny = np.shape(f)
          for jj in range(0,ny):
              dyarr[jj,ii] = dy[jj]
       elif N == 2:
           ny, nx = np.shape(f)
           for jj in range(0,ny):
               for ii in range(0,nx):
                   dyarr[jj,ii] = dy[jj]
                   dxarr[jj,ii] = dx[ii]
       else:
           nz, ny, nx = np.shape(f)
           for kk in range(0,nz):
               for jj in range(0,ny):
                   for ii in range(0,nx):
                       dyarr[kk,jj,ii] = dy[jj]
                       dxarr[kk,jj,ii] = dx[ii]

    if n==1:
       dfdy = dfdy/dx

       return dfdy
    elif n==2:
       dfdy = dfdy/dy
       dfdx = dfdx/dx

       return dfdy,dfdx
    elif n==3:
       dfdy = dfdy/dy
       dfdx = dfdx/dx

	   # ----------------------------------------
	   # Vertical derivative
	   # ----------------------------------------
       levs = np.asarray(levs)

       dfdz_new = np.zeros_like(f, dtype=float)

       # centered differences
       dfdz_new[1:-1,:,:] = (f[2:,:,:] - f[:-2,:,:]) / (levs[2:,None,None]- levs[:-2,None,None])

       # bottom boundary
       dfdz_new[0,:,:] = (f[1,:,:] - f[0,:,:]) / (levs[1] - levs[0])

       # top boundary
       dfdz_new[-1,:,:] = (f[-1,:,:] - f[-2,:,:]) / (levs[-1] - levs[-2])

       dfdz = dfdz_new

       return dfdz,dfdy,dfdx

def gradient_sphere(f, *varargs):
    """
    Return the gradient of a 2-dimensional array on a sphere given a latitude
    and longitude vector.

    The gradient is computed using central differences in the interior
    and first differences at the boundaries. The returned gradient hence has
    the same shape as the input array.

    Parameters
    ----------
    f : A 2-dimensional array containing samples of a scalar function.
    latvec: latitude vector
    lonvec: longitude vector

    Returns
    -------
    g : dfdx and dfdy arrays of the same shape as `f` giving the derivative of `f` with
        respect to each dimension.

    Examples
    --------
    temperature = temperature(pressure,latitude,longitude)
    levs = pressure vector
    lats = latitude vector
    lons = longitude vector
    >>> tempin = temperature[5,:,:]
    >>> dfdlat, dfdlon = gradient_sphere(tempin, lats, lons)

    >>> dfdp, dfdlat, dfdlon = gradient_sphere(temperature, levs, lats, lons)

    based on gradient function from /usr/lib64/python2.6/site-packages/numpy/lib/function_base.py
    """

    R_earth = 6371200.
    N = len(f.shape)  # number of dimensions
    n = len(varargs)
    argsin = list(varargs)

    if N != n:
       raise SyntaxError("dimensions of input array must match the number of remaining arguments")

    df = np.gradient(f)

    if n == 1:
        lats = argsin[0]
        dfdy = df[0]
    elif n == 2:
        lats = argsin[0]
        lons = argsin[1]
        dfdy = df[0]
        dfdx = df[1]
    elif n == 3:
        levs = argsin[0]
        lats = argsin[1]
        lons = argsin[2]
        dfdz = df[0]
        dfdy = df[1]
        dfdx = df[2]
    else:
        raise SyntaxError(
                "invalid number of arguments")

    otype = f.dtype.char
    if otype not in ['f', 'd', 'F', 'D']:
        otype = 'd'

    latarr = np.zeros_like(f).astype(otype)
    lonarr = np.zeros_like(f).astype(otype)
    if N == 1:
       nlat = np.shape(f)
       for jj in range(0,nlat):
          latarr[jj,ii] = lats[jj]
       lonarr = latarr
       lons = lats
    elif N == 2:
       nlat, nlon = np.shape(f)
       for jj in range(0,nlat):
          for ii in range(0,nlon):
             latarr[jj,ii] = lats[jj]
             lonarr[jj,ii] = lons[ii]
    else:
       nz, nlat, nlon = np.shape(f)
       for kk in range(0,nz):
          for jj in range(0,nlat):
             for ii in range(0,nlon):
                latarr[kk,jj,ii] = lats[jj]
                lonarr[kk,jj,ii] = lons[ii]

    latrad = latarr*(pi/180)

    # use central differences on interior and first differences on endpoints

    outvals = []

    dlats = np.zeros_like(lats).astype(otype)
    dlats[1:-1] = ((lats[2:] - lats[:-2]))/2.
    dlats[0] = (lats[1] - lats[0])
    dlats[-1] = (dlats[-2] - dlats[-1])

    dlons = np.zeros_like(lons).astype(otype)
    dlons[1:-1] = ((lons[2:] - lons[:-2]))/2.
    dlons[0] = (lons[1] - lons[0])
    dlons[-1] = (dlons[-2] - dlons[-1])

    # Since we differenced in the reverse direction, change the sign
    #dlats = -1*dlats

    dlatarr = np.tile(dlats,[nlon,1])
    dlatarr = np.reshape(dlatarr,[nlat,nlon])

    dlonarr = np.zeros_like(f).astype(otype)
    if N==2:
       for jj in range(0,nlat):
          for ii in range(0,nlon):
              dlonarr[jj,ii] = dlons[ii]
    elif N==3:
       for kk in range(0,nz):
          for jj in range(0,nlat):
             for ii in range(0,nlon):
                 dlonarr[kk,jj,ii] = dlons[ii]

    dlatsrad = dlatarr*(pi/180)
    dlonsrad = dlonarr*(pi/180)
    latrad = latarr*(pi/180)

    if n==1:
       dx1 = R_earth * dlatsrad
       dfdy = dfdy/dx1

       return dfdy
    elif n==2:
       dx1 = R_earth * dlatsrad
       dx2 = R_earth * np.cos(latrad) * dlonsrad

       dfdy = dfdy/dx1
       dfdx = dfdx/dx2

       return dfdy,dfdx
    elif n==3:
       dx1 = R_earth * dlatsrad
       dx2 = R_earth * np.cos(latrad) * dlonsrad

       dfdy = dfdy/dx1
       dfdx = dfdx/dx2

       nzz = np.shape(levs)
       if not nzz:
          nzz=0

       if nzz>1:
           zin = levs
           dz = np.zeros_like(zin).astype(otype)
           dz[1:-1] = (zin[2:] - zin[:-2])/2
           dz[0] = (zin[1] - zin[0])
           dz[-1] = (zin[-1] - zin[-2])
           if zin[0,1,1] > zin[1,1,1]:
               dz = dz*-1 # assume the model top is the first index and the lowest model is the last index

           dx3 = np.ones_like(f).astype(otype)
           for kk in range(0,nz):
               dx3[kk,:,:] = dz[kk]
       else:
           dx3 = np.ones_like(f).astype(otype)
           dx3[:] = dx[0]

       dfdz = dfdz/dx3
       return dfdz,dfdy,dfdx


def gradient_cendiff_latlon(f, *varargs):
    """
    Return the gradient of a 2-dimensional array given a latitude
    and longitude vector.
    
    Does NOT take into account sphereical geometry

    The gradient is computed using central differences in the interior
    and first differences at the boundaries. The returned gradient hence has
    the same shape as the input array.

    Parameters
    ----------
    f : A 2-dimensional array containing samples of a scalar function.
    latvec: latitude vector
    lonvec: longitude vector

    Returns
    -------
    g : dfdx and dfdy arrays of the same shape as `f` giving the derivative of `f` with
        respect to each dimension.

    Examples
    --------
    temperature = temperature(pressure,latitude,longitude)
    levs = pressure vector
    lats = latitude vector
    lons = longitude vector
    >>> tempin = temperature[5,:,:]
    >>> dfdlat, dfdlon = gradient_sphere(tempin, lats, lons)

    >>> dfdp, dfdlat, dfdlon = gradient_sphere(temperature, levs, lats, lons)

    based on gradient function from /usr/lib64/python2.6/site-packages/numpy/lib/function_base.py
    """

    R_earth = 6371200.
    N = len(f.shape)  # number of dimensions
    n = len(varargs)
    argsin = list(varargs)

    if N != n:
       raise SyntaxError("dimensions of input array must match the number of remaining argumens")

    df = np.gradient(f)

    if n == 1:
        lats = argsin[0]
        dfdy = df[0]
    elif n == 2:
        lats = argsin[0]
        lons = argsin[1]
        dfdy = df[0]
        dfdx = df[1]
    elif n == 3:
        levs = argsin[0]
        lats = argsin[1]
        lons = argsin[2]
        dfdz = df[0]
        dfdy = df[1]
        dfdx = df[2]
    else:
        raise SyntaxError(
                "invalid number of arguments")

    otype = f.dtype.char
    if otype not in ['f', 'd', 'F', 'D']:
        otype = 'd'

    latarr = np.zeros_like(f).astype(otype)
    lonarr = np.zeros_like(f).astype(otype)
    if N == 1:
       nlat = np.shape(f)
       for jj in range(0,nlat):
          latarr[jj,ii] = lats[jj]
       lonarr = latarr
       lons = lats
    elif N == 2:
       nlat, nlon = np.shape(f)
       for jj in range(0,nlat):
          for ii in range(0,nlon):
             latarr[jj,ii] = lats[jj]
             lonarr[jj,ii] = lons[ii]
    else:
       nz, nlat, nlon = np.shape(f)
       for kk in range(0,nz):
          for jj in range(0,nlat):
             for ii in range(0,nlon):
                latarr[kk,jj,ii] = lats[jj]
                lonarr[kk,jj,ii] = lons[ii]

    latrad = latarr*(pi/180)

    # use central differences on interior and first differences on endpoints

    outvals = []

    dlats = np.zeros_like(lats).astype(otype)
    dlats[1:-1] = ((lats[2:] - lats[:-2]))/2.
    dlats[0] = (lats[1] - lats[0])
    dlats[-1] = (dlats[-2] - dlats[-1])

    dlons = np.zeros_like(lons).astype(otype)
    dlons[1:-1] = ((lons[2:] - lons[:-2]))/2.
    dlons[0] = (lons[1] - lons[0])
    dlons[-1] = (dlons[-2] - dlons[-1])

    # Since we differenced in the reverse direction, change the sign
    #dlats = -1*dlats

    dlatarr = np.tile(dlats,[nlon,1])
    dlatarr = np.reshape(dlatarr,[nlat,nlon])

    dlonarr = np.zeros_like(f).astype(otype)
    if N==2:
       for jj in range(0,nlat):
          for ii in range(0,nlon):
             dlonarr[jj,ii] = dlons[ii]
    elif N==3:
       for kk in range(0,nz):
          for jj in range(0,nlat):
             for ii in range(0,nlon):
                 dlonarr[kk,jj,ii] = dlons[ii]

    dlatsrad = dlatarr*(pi/180)
    dlonsrad = dlonarr*(pi/180)
    latrad = latarr*(pi/180)

    if n==1:
       dx1 = dlatsrad
       dfdy = dfdy/dx1

       return dfdy
    elif n==2:
       dx1 = dlatsrad
       dx2 = dlonsrad

       dfdy = dfdy/dx1
       dfdx = dfdx/dx2

       return dfdy,dfdx
    elif n==3:
       dx1 = dlatsrad
       dx2 = dlonsrad

       dfdy = dfdy/dx1
       dfdx = dfdx/dx2

       nzz = np.shape(levs)
       if not nzz:
          nzz=0

       if nzz>1:
           zin = levs
           dz = np.zeros_like(zin).astype(otype)
           dz[1:-1] = (zin[2:] - zin[:-2])/2
           dz[0] = (zin[1] - zin[0])
           dz[-1] = (zin[-1] - zin[-2])
           if zin[0,1,1] > zin[1,1,1]:
               dz = dz*-1 # assume the model top is the first index and the lowest model is the last index

           dx3 = np.ones_like(f).astype(otype)
           for kk in range(0,nz):
               dx3[kk,:,:] = dz[kk]
       else:
           dx3 = np.ones_like(f).astype(otype)
           dx3[:] = dx[0]

       dfdz = dfdz/dx3
       return dfdz,dfdy,dfdx




def _get_gradients(u, v, dx, dy):
    #Helper function for getting convergence and vorticity from 2D arrays
    dudx, dudy = np.gradient(u, dx, dy)
    dvdx, dvdy = np.gradient(v, dx, dy)
    return dudx, dudy, dvdx, dvdy


def d_dx_centered(f, dx_3d, axis=2):
    """d/dx where x is longitude axis (axis=1). Returns same shape as f."""
    df = np.zeros_like(f)
    # interior points: central difference with local dx (dx varies with lon and lat)
    # dx_2d has shape (nlat, nlon)
    # forward/backward on boundaries
    # central interior
    df[:,:, 1:-1] = (f[:,:, 2:] - f[:,:, :-2]) / (dx_3d[:,:, 2:] + dx_3d[:,:, :-2]) 
    # first column (forward)
    df[:,:, 0] = (f[:,:, 1] - f[:,:, 0]) / dx_3d[:,:, 0]
    # last column (backward)
    df[:,:, -1] = (f[:,:, -1] - f[:,:, -2]) / dx_3d[:,:, -1]
    return df

def d_dy_centered(f, dy_3d, axis=1):
    """d/dy where y is latitude axis (axis=0). Returns same shape as f."""
    df = np.zeros_like(f)
    # interior central
    # dy is 1D length nlat; expand to (nlat, nlon) by broadcasting
    df[:,1:-1, :] = (f[:,2:, :] - f[:,:-2, :]) / (dy_3d[:,2:, :] + dy_3d[:,:-2, :]) 
    # first row (forward)
    df[:,0, :] = (f[:,1, :] - f[:,0, :]) / dy_3d[:,0, :]
    # last row (backward)
    df[:,-1, :] = (f[:,-1, :] - f[:,-2, :]) / dy_3d[:,-1, :]
    return df

def vertical_vorticity(u, v, dx, dy, grid_opt):
    '''
Calculate the vertical vorticity of the horizontal wind. The grid
must have a constant spacing in each direction.

u, v : 2 dimensional arrays
Arrays with the x and y components of the wind, respectively.
X must be the first dimension and y the second.

dx : scalar or array
The grid spacing in the x-direction

dy : scalar or array
The grid spacing in the y-direction

grid_opt: 1 for cartesian grid
          2 for lat/lon grid

Returns : 2 dimensional array
The vertical vorticity
'''

    if grid_opt == 1:
       dudy,dudx = gradient_cartesian(u, dy, dx)
       dvdy,dvdx = gradient_cartesian(v, dy, dx)
    else:
       dudy,dudx = gradient_sphere(u, dy, dx)
       dvdy,dvdx = gradient_sphere(v, dy, dx)

    return dvdx - dudy

def h_convergence(u, v, dx, dy):
    '''
Calculate the horizontal convergence of the horizontal wind. The grid
must have a constant spacing in each direction.

u, v : 2 dimensional arrays
Arrays with the x and y components of the wind, respectively.
X must be the first dimension and y the second.

dx : scalar
The grid spacing in the x-direction

dy : scalar
The grid spacing in the y-direction

Returns : 2 dimensional array
The horizontal convergence
'''
    dudx, dudy, dvdx, dvdy = _get_gradients(u, v, dx, dy)
    return dudx + dvdy

def geostrophic_latlon(ghgt, lats, lons):
    '''
Calculate geostrophic wind on a latitude/longitude grid

Input:
                 
   ghgt(lats,lons): 2 dimensional array of geopotential height
   
   lats(lats) : latitude vector
   lons(lons) : longitude array

Output:

   ug(lats,lons), vg(lats,lons): 2 dimensional geostrophic u and v 
                             wind arrays dimensioned by (lats,lons).
                             Arrays correspond to the x and y 
                 components of the geostrophic wind, 
                 respectively.
'''
    # 2D latitude array
    glats = np.zeros_like(ghgt).astype('f')      
    for jj in range(0,len(lats)):
        for ii in range(0,len(lons)):    
            glats[jj,ii] = lats[jj]

    # Coriolis parameter
    f = 2*(7.292e-05)*np.sin(np.deg2rad(glats))    

    ghgt = ndimage.gaussian_filter(ghgt,0.75)
    
    geop = ghgt * 9.81
    dphidy,dphidx = gradient_sphere(geop, lats, lons)
    
    ug = -dphidy/f
    vg = dphidx/f
    
    return ug, vg
    
def geostrophic_cartesian(u, v, ghgt, lats, dy, dx):
    '''
Calculate geostrophic wind on a latitude/longitude grid

Input:
   
   u,v : 2 dimensional u and v wind arrays 
         corresponding to the x and y 
     components of the wind, respectively.
                 
   ghgt: 2 dimensional array of geopotential height
   
   lats : latitude array

Output:

   ug,vg : 2 dimensional geostrophic u and v 
           wind arrays corresponding to the x and y 
       components of the geostrophic wind, respectively.
'''

    # Coriolis parameter
    f = 2*(7.292e-05)*np.sin(np.deg2rad(lats))    
    ghgt = ndimage.gaussian_filter(ghgt,0.75)
    
    geop = ghgt * 9.81
    dummy,dphidy,dphidx = gradient_cartesian(geop, geop[:,0,0], dy, dx)
    
    ug = -dphidy/f
    vg = dphidx/f    
    
    return ug, vg
def hadvection_cartesian(datain, u, v, deltax, deltay):
    '''
Calculate the vertical vorticity on a Cartesian grid

Input:
   datain(y,x)    : 2 dimensional array to compute advection of
   u(y,x), v(y,x) : 2 dimensional u and v wind arrays                                 
                    Arrays correspond to the x and y 
            components of the wind, respectively.
   deltax     : horizontal x grid spacing in meters
   deltay     : horiztional y grid spacing in meters

Output: 

   dataout(y,x): Two dimensional array with the horizontal
         advection of datain
'''
    sh = np.shape(datain)
    n = len(sh)
    
    if n == 2:
        datady,datadx = gradient_cartesian(datain, deltay, deltax)
    else:
        datadz,datady,datadx = gradient_cartesian(datain, datain[:,0,0], deltay, deltax)        
    
    dataout = -u*datadx -v*datady
    
    return dataout
    
def hadvection_latlon(u, v, datain, lats, lons):
    '''
Calculate horizontal advection on a latitude/longitude grid

Input:

   datain(lats,lons): 2 dimensional array to compute advection of

   u(lats,lons), v(lats,lons) : 2 dimensional u and v wind arrays 
                             dimensioned by (lats,lons).
                             Arrays correspond to the x and y 
                 components of the wind, respectively.

   lats(lats) : latitude vector
   lons(lons) : longitude vector

Output:

   dataout(lats,lons): Two dimensional array with the
                        horizontal advection of data
'''
    datady,datadx = gradient_sphere(datain, lats, lons)
    dataout = -u*datadx -v*datady
    
    return dataout
def vertical_vorticity_latlon(u, v, lats, lons, abs_opt):
    '''
Calculate the vertical vorticity on a latitude/longitude grid

Input:
   u(lats,lons), v(lats,lons) : 2 dimensional u and v wind arrays 
                                dimensioned by (lats,lons).
                                Arrays correspond to the x and y 
                    components of the wind, respectively.

   lats(lats) : latitude vector
   lons(lons) : longitude array

   abs_opt: 1 to compute absolute vorticity
            0 for relative vorticity only

Output: 

   vert_vort(lats,lons): Two dimensional array of vertical voriticity
'''
    dudy,dudx = gradient_sphere(u, lats, lons)
    dvdy,dvdx = gradient_sphere(v, lats, lons)
    
    if abs_opt == 1 :
       # 2D latitude array
       glats = np.zeros_like(u).astype('f')      
       for jj in range(0,len(lats)):
           for ii in range(0,len(lons)):    
               glats[jj,ii] = lats[jj]

       # Coriolis parameter
       f = 2*(7.292e-05)*np.sin(np.deg2rad(glats))    
       
    else:   
       f = 0.
    
    zeta = dvdx - dudy
    vert_vort = zeta + f  

    return vert_vort

def vertical_vorticity_cartesian(u, v, lats, deltax, deltay, abs_opt):
    '''
Calculate the vertical vorticity on a Cartesian grid

Input:
   u(y,x), v(y,x) : 2 dimensional u and v wind arrays                                 
                    Arrays correspond to the x and y 
            components of the wind, respectively.

   lats(lats) : 2D latitude array
   deltax     : horizontal x grid spacing in meters
   deltay     : horiztional y grid spacing in meters

   abs_opt: 1 to compute absolute vorticity
            0 for relative vorticity only

Output: 

   vert_vort(y,x): Two dimensional array of vertical voriticity
'''
    dudy,dudx = gradient_cartesian(u, deltay, deltax)
    dvdy,dvdx = gradient_cartesian(v, deltay, deltax)
        
    iy, ix = u.shape
    
    if abs_opt == 1 :
       # Coriolis parameter
       f = 2*(7.292e-05)*np.sin(np.deg2rad(lats))    
       
    else:   
       f = 0.
    
    zeta = dvdx - dudy
    vert_vort = zeta + f  

    return vert_vort

def thermal_wind_cartesian(
        T,
        lats,
        dx,
        dy,
        R=287.0,
        Omega=7.2921e-5):
    """
    Compute thermal-wind shear on a Cartesian grid.

    Equivalent to thermal_wind_isobaric_latlon().

    Parameters
    ----------
    T : ndarray (nz,ny,nx)
        Temperature (K)

    lats : ndarray (ny,nx)
        Latitude field used for Coriolis parameter

    dx,dy : float
        Cartesian grid spacing (m)

    R : float
        Gas constant for dry air

    Omega : float
        Earth's rotation rate

    Returns
    -------
    du_dlnp : ndarray (nz,ny,nx)
        ∂u_g / ∂ln(p)

    dv_dlnp : ndarray (nz,ny,nx)
        ∂v_g / ∂ln(p)
    """

    import numpy as np

    nz, ny, nx = T.shape

    # Coriolis parameter
    f = 2.0 * Omega * np.sin(np.deg2rad(lats))

    # avoid singularities near equator
    f = np.where(np.abs(f) < 1.0e-5, np.nan, f)

    dTdy = np.zeros_like(T)
    dTdx = np.zeros_like(T)

    for kk in range(nz):

        dTdy[kk,:,:], dTdx[kk,:,:] = gradient_cartesian(
            T[kk,:,:],
            dy,
            dx
        )

    du_dlnp = -(R/f)[None,:,:] * dTdy
    dv_dlnp =  (R/f)[None,:,:] * dTdx

    return du_dlnp, dv_dlnp

def thermal_wind_sphere(thickness_in, lats, lons):
    '''
Calculate the thermal wind on a latitude/longitude grid

Input:
   thickness_in(lats,lons) : 2 dimensional geopotential height thickness array 
                             dimensioned by (lats,lons).


   lats(lats) : latitude vector
   lons(lons) : longitude vector


Output: 

   thermal_wind_u(lats,lons), thermal_wind_v(lats,lons): Two dimensional arrays of 
                                                         u- and v- components of 
                             thermal wind vector
'''
    
    # Smooth the thicknesses
    thickness_in = ndimage.gaussian_filter(thickness_in,0.75)
    
    dthickdy,dthickdx = gradient_sphere(thickness_in, lats, lons)

       
    # 2D latitude array
    glats = np.zeros_like(thickness_in).astype('f')      
    for jj in range(0,len(lats)):
        for ii in range(0,len(lons)):    
            glats[jj,ii] = lats[jj]

    # Coriolis parameter
    f = 2*(7.292e-05)*np.sin(np.deg2rad(glats))    
    
           
    thermal_wind_u = -1*(9.81/f)*dthickdy
    thermal_wind_v = (9.81/f)*dthickdx

    return thermal_wind_u, thermal_wind_v

import numpy as np

def thermal_wind_isobaric_latlon(T, lat, lon, p, R=287.0, Omega=7.2921e-5, a=6371000.0):
    """
    Compute thermal wind (vertical shear of geostrophic wind)
    on a latitude–longitude grid.

    Parameters
    ----------
    T : ndarray (nz, ny, nx)
        Temperature (K)
    lat : ndarray (ny,)
        Latitude in degrees
    lon : ndarray (nx,)
        Longitude in degrees
    p : ndarray (nz,)
        Pressure levels (Pa)
    R : float
        Gas constant for dry air
    Omega : float
        Earth's rotation rate (rad/s)
    a : float
        Earth's radius (m)

    Returns
    -------
    du_dlnp : ndarray (nz, ny, nx)
        Zonal thermal wind (∂u/∂ln p)
    dv_dlnp : ndarray (nz, ny, nx)
        Meridional thermal wind (∂v/∂ln p)
    """

    # Convert to radians
    lat_rad = np.deg2rad(lat)
    lon_rad = np.deg2rad(lon)

    # Grid spacing in radians
    dphi = np.gradient(lat_rad)
    dlambda = np.gradient(lon_rad)

    # Coriolis parameter
    f = 2 * Omega * np.sin(lat_rad)  # (ny,)
    f = f[:, None]  # expand to (ny,1)

    # Avoid division near equator
    f = np.where(np.abs(f) < 1e-5, np.nan, f)

    # Compute temperature gradients
    dT_dphi = np.gradient(T, axis=1) / dphi[None, :, None]
    dT_dlambda = np.gradient(T, axis=2) / dlambda[None, None, :]

    # Convert to physical space
    dT_dy = dT_dphi / a
    dT_dx = dT_dlambda / (a * np.cos(lat_rad)[None, :, None])

    # Thermal wind components
    du_dlnp = -(R / f)[None, :, :] * dT_dy
    dv_dlnp = (R / f)[None, :, :] * dT_dx

    return du_dlnp, dv_dlnp


def eliassen_palm_flux_sphere(geop,theta,lats,lons,levs):
    """

   Computes the 3-D Eliassen-Palm flux vectors and divergence on a 
   latitude/longitude grid with any vertical coordinate 
   
   Computation is Equation 5.7 from:
   R. A. Plumb, On the Three-dimensional Propagation of Stationary Waves, J. Atmos. Sci., No. 3, 42 (1985).

   Input:    
       geop:      3D geopotential (m^2 s-2)
       theta:     3D potential temperature (K)
       lats,lons: 1D latitude and longitude vectors
       levs:      1D pressure vector (Pa)

   Output:      
      Fx, Fy, Fz: Eliassen-Palm flux x, y, z vector components
      divF: Eliassen-Palm flux divergence
   

   Steven Cavallo
   March 2014
   University of Oklahoma
    
    """
    import utilities_modules as um
    
    iz, iy, ix = geop.shape
    
    # First need to filter out numeric nans    
    geop = um.filter_numeric_nans(geop,0,0,'low')    
    theta = um.filter_numeric_nans(theta,200,0,'low')
    theta = um.filter_numeric_nans(theta,10000,0,'high')

    theta_anom, theta_anom_std = spatial_anomaly(theta,1) 
    geop_anom , geop_anom_std = spatial_anomaly(geop,1)          
        
    latarr = np.zeros_like(geop).astype('f')    
    farr = np.zeros_like(geop).astype('f')    
    for kk in range(0,iz):
        for jj in range(0,iy):            
            latarr[kk,jj,:] = lats[jj]
            farr[kk,jj,:] = 2*omeg_e*np.sin(lats[jj]*(np.pi/180))
          
    psi = geop / farr     
    psi_anom, psi_anom_std = spatial_anomaly(psi,1) 
        
    pres = np.zeros_like(theta_anom).astype('f')   
    for kk in range(0,iz):      
        pres[kk,:,:] = levs[kk]
    
    coef = pres*np.cos(latarr*(np.pi/180))    
    arg1 = coef/( 2*np.pi*(R_earth**2)*np.cos(latarr*(np.pi/180))*np.cos(latarr*(np.pi/180)) )
    arg2 = coef/( 2*np.pi*(R_earth**2)*np.cos(latarr*(np.pi/180)) )
    arg3 = coef*(2*(omeg_e**2)*np.sin(latarr*(np.pi/180))*np.sin(latarr*(np.pi/180)))
   
    dthdz, yy, xx = gradient_cendiff_latlon(theta, geop/g, lats, lons) 
    xx, dthdy, dthdx = gradient_cendiff_latlon(theta_anom, geop/g, lats, lons)        
    dpsidz, dpsidy, dpsidx = gradient_cendiff_latlon(psi_anom, geop/g, lats, lons)          
    d2psidxdz, d2psidxdy, d2psidx2 = gradient_cendiff_latlon(dpsidx, geop/g, lats, lons)     
    aaa, d2psidxdz, ccc = gradient_cendiff_latlon(dpsidz, geop/g, lats, lons) 

    N2 = (g/theta)*(dthdz)
    arg4 = arg3/(N2*R_earth*np.cos(latarr*(np.pi/180)))        
    
    Fx = arg1*( dpsidx**2      - (psi_anom*d2psidx2))
    Fy = arg2*((dpsidy*dpsidx) - (psi_anom*d2psidxdy))
    Fz = arg4*((dpsidx*dpsidz) - (psi_anom*d2psidxdz))          
    
    Fx_z, Fx_y, Fx_x = gradient_sphere(Fx, geop/g, lats, lons)    
    Fy_z, Fy_y, Fy_x = gradient_sphere(Fy, geop/g, lats, lons)    
    Fz_z, Fz_y, Fz_x = gradient_sphere(Fz, geop/g, lats, lons)    
       
    divF = Fx_x + Fy_y + Fz_z
    
    return Fx, Fy, Fz, divF


def epv_sphere(theta,pres,u,v,lats,lons):
    """

   Computes the Ertel Potential Vorticity (PV) on a latitude/longitude grid

   Input:    

       theta:       3D potential temperature array on isobaric levels
       pres:        3D pressure array
       u,v:         3D u and v components of the horizontal wind on isobaric levels
       lats,lons:   1D latitude and longitude vectors

   Output:
      
      epv: Ertel PV in potential vorticity units (PVU)
   

   Steven Cavallo
   October 2012
   University of Oklahoma
    
    """
    iz, iy, ix = theta.shape
    

    dthdp, dthdy, dthdx = gradient_sphere(theta, pres, lats, lons)
    dudp, dudy, dudx = gradient_sphere(u, pres, lats, lons)
    dvdp, dvdy, dvdx = gradient_sphere(v, pres, lats, lons)    

    avort = np.zeros_like(theta).astype('f')   
    for kk in range(0,iz):       
        avort[kk,:,:] = vertical_vorticity_latlon(u[kk,:,:].squeeze(), v[kk,:,:].squeeze(), lats, lons, 1)

    epv = (-9.81*(-dvdp*dthdx - dudp*dthdy + avort*dthdp))*10**6


    return epv
    
def epv_cartesian(theta,pres,u,v,lats,deltax,deltay):
    """

   Computes the Ertel Potential Vorticity (PV) on a Cartesian grid

   Input:    

       theta:       3D potential temperature array on isobaric levels
       pres:        1D pressure vector
       u,v:         3D u and v components of the horizontal wind on isobaric levels
       lats:        2D latitude array
       deltax, deltay: x and y horizontal grid spacing in meters

   Output:
      
      epv: Ertel PV in potential vorticity units (PVU)
   

   Steven Cavallo
   October 2012
   University of Oklahoma
    
    """
    iz, iy, ix = theta.shape
    
    dthdp, dthdy, dthdx = gradient_cartesian(theta, pres, deltay, deltax)
    dudp, dudy, dudx = gradient_cartesian(u, pres, deltay, deltax)
    dvdp, dvdy, dvdx = gradient_cartesian(v, pres, deltay, deltax)

    avort = np.zeros_like(theta).astype('f')   
    for kk in range(0,iz):       
        avort[kk,:,:] = vertical_vorticity_cartesian(u[kk,:,:].squeeze(), v[kk,:,:].squeeze(), lats, deltax, deltay, 1)

    epv = (-9.81*(-dvdp*dthdx - dudp*dthdy + avort*dthdp))*10**6


    return epv


    
def interp2pv(pv, fval, pv_surf):
    """

   Linearly interpolates a field to a PV surface

   Input:    

       pv - 3D array that contains the PV at common levels (P or theta)
       fval - 3D field to interpolate
       pv_surf - potential vorticity surface to interpolate onto

    Steven Cavallo
    October 2012
    University of Oklahoma
    
    """
    iz, iy, ix = pv.shape
    
    # Scan  from the top of the model downward.
    # The zeroth index is assumed to correspond to the top of the model.
    trop = fval[0,:,:].squeeze() 

    for jj in range(iy):
       for ii in range(ix):  

           aa = np.ravel(pv[:,jj,ii]>pv_surf)
           pvcol = pv[:,jj,ii].squeeze() 
           minpv = np.min(pvcol)

           if ( minpv >= pv_surf ):
               # If there are no PV values in the column less than what is desired to interpolate onto, then use value closest to the surface
               trop[jj,ii] = fval[-1,jj,ii]
           elif ( pv[0,jj,ii] <= pv_surf ):
               # If PV at the model top is less than what is desired to interpolate onto, then use the value at the top of the model
               trop[jj,ii] = fval[0,jj,ii]
           else:               
               for kk in range(1,iz):      
                   # linearly interpolate between the closest levels
                   if pv[kk,jj,ii] < pv_surf:
                       m = (fval[kk-1,jj,ii] - fval[kk,jj,ii]) / (pv[kk-1,jj,ii] - pv[kk,jj,ii])
                       trop[jj,ii] = m * (pv_surf - pv[kk,jj,ii]) + fval[kk,jj,ii]
                       break


    return trop

def spatial_anomaly(varin,slice_option):
    """

   Computes the spatial anomaly of varin

   Input:    

       varin:        3D array of variable to compute anomaly of
       slice_option: 1 to compute anomaly of second dimension
                     2 to compute anomaly of third dimension

   Output:
      
      varanom: Anomaly of varin
      varanom_std = Standardized anomaly of varin
   

   Steven Cavallo
   March 2014
   University of Oklahoma
    
    """
    iz, iy, ix = varin.shape
        
    mvar = np.ma.masked_array(varin,np.isnan(varin)) 
    
    tmp = np.zeros_like(varin).astype('f')  
    tmp_std = np.zeros_like(varin).astype('f')  
    
    if slice_option == 1:
        var_mean = np.mean(mvar,2)
        var_std = np.std(mvar,2)
        for kk in range(0,iz): 
            for jj in range(0,iy):     
                tmp[kk,jj,:] = varin[kk,jj,:] - var_mean[kk,jj]    
                tmp_std[kk,jj,:] = var_std[kk,jj]
    else:
        var_mean = np.mean(mvar,1)
        var_std = np.std(mvar,1)
        for kk in range(0,iz): 
            for ii in range(0,ix):     
                tmp[kk,:,ii] = varin[kk,:,ii] - var_mean[kk,ii]    
                tmp_std[kk,:,ii] = var_std[kk,ii]    
            
    varanom = tmp
    varanom_std = tmp/tmp_std
    
    return varanom, varanom_std

def rmse(predictions, targets):    
    comp = np.sqrt(((predictions - targets) ** 2))
    return np.mean(np.ma.MaskedArray(comp, np.isnan(comp))) 

def bias(predictions, targets):    
    comp = predictions - targets
    return np.mean(np.ma.MaskedArray(comp, np.isnan(comp))) 

def relative_error(predictions, targets):    
    comp = ((predictions - targets)/targets) * 100
    return np.mean(np.ma.MaskedArray(comp, np.isnan(comp))) 

def find_amplitude(datain,dataininds,thresh,min_or_max):
    """

   Finds the amplitude of datain

   Input:    

       datain - 2D data array 
       dataininds - masked array of indices denoting section of datain array to search for minimum or maximum
       thresh - threshold min/max of datain
       min_or_max - 'min' to find the amplitude from a minimum and 'max' to find the amplitude from a maximum

    Steven Cavallo
    February 2013
    University of Oklahoma
    
    """

   

    import utilities_modules as um
    import numpy as np
    datain = um.filter_numeric_nans(datain,thresh,thresh,'high')
            
    datasave = datain
    
    if min_or_max == 'min':
        mininds=np.where(datain==np.min(datain[dataininds]))   
    else:
        mininds=np.where(datain==np.max(datain[dataininds]))        
    mininds2 = np.ma.getdata(mininds)    
    
    minval = datasave[mininds2[0],mininds2[1]]       
       
    #datain = ndimage.gaussian_filter(datain,0.75)
    datain = ndimage.gaussian_filter(datain,5.0)
    
    [iy,ix] = np.shape(datain)
    minsearch = np.min(mininds2)       
    amps = np.zeros(8)
    for ii in range(0,8):
        for jj in range(minsearch-1,0,-1):
        # Search up
            if ii==0:
                try:
                    if datain[jj-1,mininds2[1]] < datain[jj,mininds2[1]]:           
                        amps[ii] = datasave[jj,mininds2[1]] - minval
                        break
                except:
                    continue
                    
        # Search NE
            if ii==1:
                try:         
                    if datain[jj-1,jj+1] < datain[jj,jj]:           
                        amps[ii] = datasave[jj,jj] - minval
                        break   
                except:
                    continue

        # Search right
            if ii==2:
                try:         
                    if datain[mininds2[0],jj+1] < datain[mininds2[0],jj]:           
                        amps[ii] = datasave[mininds2[0],jj] - minval
                        break                 
                except:
                    continue

       # Search SE
            if ii==3:
                try:         
                    if datain[jj+1,jj+1] < datain[jj,jj]:           
                        amps[ii] = datasave[jj,jj] - minval
                        break                
                except:
                    continue
         
       # Search down
            if ii==4:
                try:         
                    if datain[jj+1,mininds2[1]] < datain[jj,mininds2[1]]:           
                        amps[ii] = datasave[jj,mininds2[1]] - minval
                        break         
                except:
                    continue

       # Search SW
            if ii==5:
                try:         
                    if datain[jj+1,jj-1] < datain[jj,jj]:           
                        amps[ii] = datasave[jj,jj] - minval
                        break             
                except:
                    continue
         
       # Search left
            if ii==6:
                try:         
                    if datain[mininds2[0],jj-1] < datain[mininds2[0],jj]:           
                        amps[ii] = datasave[mininds2[0],jj] - minval
                        break         
                except:
                    continue

       # Search NW
            if ii==7:
                try:                 
                    if datain[jj-1,jj-1] < datain[jj,jj]:           
                        amps[ii] = datasave[jj,jj] - minval
                        break             
                except:
                    continue


    try:
       ampinds = np.where((amps>=1) & (amps<=50))
       #ampout = np.min(amps[ampinds])
       
       ampsort = np.sort(amps[ampinds])
       ampout = np.median(ampsort[0:2])
    except:
       ampout = float('NaN')

    
    #ampout = np.median(amps)
    
    return ampout

def readsounding(fname):
    """

    Reads a sounding text file from the University of Wyoming web page

    Useage example:    

    data,fieldnames = readsounding(wyoming_sounding_textfile)
    print fieldnames

    pres=data["pres"]
    temp=data["temp"]
    dwpt=data["dwpt"]
    hght=data["hght"]
    theta=data["thta"]
    thetae=data["thte"]
    mixr=data["mixr"]
    thetav=data["thtv"]

    Steven Cavallo
    September 2014
    University of Oklahoma
    
    """
    
    data={}
    fieldnames={}

    fid=open(fname)
    lines=fid.readlines()
    nlines=len(lines)
    #ndata=nlines-34
    ndata = nlines-2
    output={}
    fields=lines[3].split()
    units=lines[4].split()
    # First line for WRF profiles differs from the UWYO soundings
    header=lines[0]
    if header[:5]=='00000':
        # WRF profile
        data['StationNumber']='-99999'
        data['Longitude']=float(header.split()[5].strip(","))
        data['Latitude']=float(header.split()[6])
        data['SoundingDate']=header.split()[-1]
    else:
        data['StationNumber']=header[:5]
        dstr=(' ').join(header.split()[-4:])
        data['SoundingDate']=datetime.datetime.strptime(dstr,"%HZ %d %b %Y").strftime("%Y-%m-%d_%H:%M:%S")
    for ff in fields:
        output[ff.lower()]=np.zeros((ndata))-999.
    lhi=[1, 9,16,23,30,37,46,53,58,65,72]
    rhi=[7,14,21,28,35,42,49,56,63,70,77]
    lcounter=5
    for line,idx in zip(lines[6:],range(ndata)):
        lcounter+=1
        try: output[fields[0].lower()][idx]=float(line[lhi[0]:rhi[0]])
        except ValueError: break
        for ii in range(1,len(rhi)):
            try:
                # Debug only:
                # print fields[ii].lower(), float(line[lhi[ii]:rhi[ii]].strip())
                output[fields[ii].lower()][idx]=float(line[lhi[ii]:rhi[ii]].strip())
            except ValueError:
                pass
    for field in fields:        
        ff=field.lower()
        data[ff]=np.ma.masked_values(output[ff],-999.)
        fieldnames[ff] = field
    
    return data, fieldnames

def barometric_equation(presb_pa,tempb_k,deltah_m,Gamma=-0.0065):
    """The barometric equation models the change in pressure with 
    height in the atmosphere.

    INPUTS: 
    presb_k (pa):     The base pressure
    tempb_k (K):      The base temperature
    deltah_m (m):     The height differential between the base height and the 
                      desired height
    Gamma [=-0.0065]: The atmospheric lapse rate

    OUTPUTS
    pres (pa):        Pressure at the requested level

    REFERENCE:
    http://en.wikipedia.org/wiki/Barometric_formula
    """

    return presb_pa*(tempb_k/(tempb_k+Gamma*deltah_m))**(g*m_a/(Rstar_a*Gamma))

def barometric_equation_inv(heightb_m,tempb_k,presb_pa,prest_pa,Gamma=-0.0065):
    """The barometric equation models the change in pressure with height in 
    the atmosphere. This function returns altitude given 
    initial pressure and base altitude, and pressure change.

    INPUTS: 
    heightb_m (m):
    presb_pa (pa):    The base pressure
    tempb_k (K)  :    The base temperature
    deltap_pa (m):    The pressure differential between the base height and the 
                      desired height

    Gamma [=-0.0065]: The atmospheric lapse rate

    OUTPUTS
    heightt_m

    REFERENCE:
    http://en.wikipedia.org/wiki/Barometric_formula
    """


    return heightb_m + tempb_k*((presb_pa/prest_pa)**(Rstar_a*Gamma/(g*m_a))-1)/Gamma

def mean_confidence_interval(data, confidence=0.95):
    a = 1.0*np.array(data)
    n = len(a)
    m, se = np.mean(a), scipy.stats.sem(a)
    h = se * sp.stats.t.ppf((1+confidence)/2., n-1)
    return h, m-h, m+h
    

def bootstrap(data,boot_num,alpha):
    import numpy.matlib
    data = 1.0*np.array(data)
    datavec = np.reshape(data, (np.prod(np.size(data)),1));
    n = len(datavec)
    boot_means = np.empty([boot_num])
    for i in np.arange(0,boot_num,1):
        current_boot = np.nanstd(datavec)*np.matlib.randn((n)) + np.nanmean(datavec)
        boot_means[i] = np.nanmean(current_boot)
    
    ci_limits = [100.0*alpha/2.0,100.0*(1.0-alpha/2.0)]
        
    ci_upper = np.percentile(boot_means,ci_limits[0])
    ci_lower = np.percentile(boot_means,ci_limits[1])
    if ci_upper > ci_lower:
        ci_limits_out = [ci_lower,ci_upper]    
    else:
        ci_limits_out = [ci_upper,ci_lower]  

    return boot_means,ci_limits_out

def bootstrap_twosamps(data1,data2,boot_num,alpha):
    import numpy.matlib
 
    data1vec = np.reshape(data1, (np.prod(np.size(data1)),1));
    data2vec = np.reshape(data2, (np.prod(np.size(data2)),1));    
       
    data1mean = np.nanmean(data1vec)
    data1std = np.nanstd(data1vec)
    data2mean = np.nanmean(data2vec)
    data2std = np.nanstd(data2vec)
    
        
    n = len(data1vec)
    n2 = len(data2vec)
    boot_means = np.empty([boot_num])
    for i in np.arange(0,boot_num,1):
        boot1 = data1std*np.matlib.randn((n)) + data1mean
        boot2 = data2std*np.matlib.randn((n2)) + data2mean
        boot_means[i] = np.nanmean(boot1) - np.nanmean(boot2)
    
    ci_limits = [100.0*alpha/2.0,100.0*(1.0-alpha/2.0)]
    
    
    ci_upper = np.percentile(boot_means,ci_limits[0])
    ci_lower = np.percentile(boot_means,ci_limits[1])
    if ci_upper > ci_lower:
        ci_limits_out = [ci_lower,ci_upper]    
    else:
        ci_limits_out = [ci_upper,ci_lower]  
    return boot_means,ci_limits_out



def qg_omega_solver(f0, sigma, dx, dy, dp, zeta_adv, temp_adv, max_iter=500, tol=1e-6):
    """
    Solve QG omega equation using iterative relaxation.

    Parameters:
    -----------
    f0 : float
        Coriolis parameter (constant)
    sigma : float
        Static stability parameter
    dx, dy : float
        Horizontal grid spacing (m)
    dp : float
        Pressure spacing (Pa)
    zeta_adv : 3D array
        Differential vorticity advection term
    temp_adv : 3D array
        Temperature advection term
    max_iter : int
        Maximum iterations
    tol : float
        Convergence tolerance

    Returns:
    --------
    omega : 3D array
        Vertical motion (Pa/s)
    """

    nz, ny, nx = zeta_adv.shape
    omega = np.zeros_like(zeta_adv)

    # Forcing term (simplified QG forcing)
    forcing = f0 * zeta_adv + (1.0 / sigma) * temp_adv

    # Finite-difference coefficients
    dx2 = dx**2
    dy2 = dy**2
    dp2 = dp**2
    coef = 2/dx2 + 2/dy2 + f0**2/dp2

    for iteration in range(max_iter):
        omega_old = omega.copy()

        # Update interior points
        for k in range(1, nz-1):
            for j in range(1, ny-1):
                for i in range(1, nx-1):

                    laplacian_xy = (
                        (omega[k, j, i+1] + omega[k, j, i-1]) / dx2 +
                        (omega[k, j+1, i] + omega[k, j-1, i]) / dy2
                    )

                    vertical_term = (
                        f0**2 * (omega[k+1, j, i] + omega[k-1, j, i]) / dp2
                    )

                    omega[k, j, i] = (
                        (laplacian_xy + vertical_term - forcing[k, j, i])
                        / coef
                    )

        # Convergence check
        error = np.max(np.abs(omega - omega_old))
        if error < tol:
            print(f"Converged in {iteration} iterations")
            break

    return omega


def compute_qg_forcing_cartesian(
        u, v, T,
        lats,
        f0, p,
        dx, dy,
        R=287.0):

    import numpy as np

    nz, ny, nx = u.shape

    # -----------------------------
    # pressure array
    # -----------------------------

    p3d = np.zeros_like(T).astype('f')

    for kk in range(nz):
        p3d[kk,:,:] = p[kk]

    # -----------------------------
    # helper derivative operators
    # -----------------------------

    def d_dx(F):
        return gradient_cartesian(F, p, dy, dx)[2]

    def d_dy(F):
        return gradient_cartesian(F, p, dy, dx)[1]

    dp3d = np.zeros_like(T)
    #dp = np.gradient(p)
    dp = np.zeros_like(p)
    dp[1:-1] = (p[2:] -p[:-2])
    dp[0] = (p[1] - p[0])
    dp[-1] = (p[-1] - p[-2])    
    for k in range(nz):
        dp3d[k,:,:] = dp[k]
    def d_dp(F):
        dFdp = np.zeros_like(F)

        dFdp[1:-1,:,:] = (F[2:,:,:] - F[:-2,:,:]) / (p[2:,None,None] -p[:-2,None,None])

        dFdp[0,:,:] = (F[1,:,:] - F[0,:,:]) / (p[1] - p[0])

        dFdp[-1,:,:] = (F[-1,:,:] - F[-2,:,:]) / (p[-1] - p[-2])
        
        return dFdp
#        return (
#            np.roll(F,-1,axis=0)
#           - np.roll(F,1,axis=0)
#        ) / (2.0*dp3d)

    def laplacian_cart(F):

        lap = np.zeros_like(F)

        for kk in range(nz):

            dFdy, dFdx = gradient_cartesian(
                F[kk,:,:],
                dy,
                dx
            )

            d2Fdy2, dum = gradient_cartesian(
                dFdy,
                dy,
                dx
            )

            dum, d2Fdx2 = gradient_cartesian(
                dFdx,
                dy,
                dx
            )

            lap[kk,:,:] = d2Fdx2 + d2Fdy2

        return lap

    # -----------------------------
    # vorticity
    # -----------------------------

    zeta = np.zeros_like(T)

    for kk in range(nz):

        zeta[kk,:,:] = vertical_vorticity_cartesian(
            u[kk,:,:],
            v[kk,:,:],
            lats,
            dx,
            dy,
            1
        )

    # -----------------------------
    # gradients
    # -----------------------------

    dzeta_dp = d_dp(zeta)
    dzeta_dy = d_dy(zeta)
    dzeta_dx = d_dx(zeta)

    dT_dp = d_dp(T)
    dT_dy = d_dy(T)
    dT_dx = d_dx(T)

    # -----------------------------
    # advection
    # -----------------------------

    vort_adv = -u*dzeta_dx - v*dzeta_dy

    temp_adv = -u*dT_dx - v*dT_dy

    # -----------------------------
    # traditional omega forcing
    # -----------------------------

    vort_adv_term = -f0 * d_dp(vort_adv)

    temp_adv_term = -(R/p3d) * laplacian_cart(
        temp_adv
    )

    theta = T * (100000./p3d)**0.286

    dln_theta_dp = d_dp(
        np.log(theta)
    )

    sigma = -(R*T/p3d) * dln_theta_dp

    print("Printing temp_adv_term")
    print(np.nanmin(temp_adv_term),np.nanmax(temp_adv_term))

    print("Printing vort_adv_term")
    print(np.nanmin(vort_adv_term),np.nanmax(vort_adv_term))

    forcing = (
        vort_adv_term +
        temp_adv_term
    )

    print("Printing forcing term")
    print(np.nanmin(forcing),np.nanmax(forcing))

    # -----------------------------
    # thermal wind
    # -----------------------------

    du_dlnp, dv_dlnp = \
        thermal_wind_cartesian(
            T,
            lats,
            dx,
            dy
        )

    dudp = du_dlnp / p3d
    dvdp = dv_dlnp / p3d

    thermalwind_adv = (
        -2.0 *
        (
            dudp*dzeta_dx +
            dvdp*dzeta_dy
        )
    )

    sutcliffe_trenberth_term = (
        f0 *
        thermalwind_adv
    )

    # -----------------------------
    # Q vectors
    # -----------------------------

    dudp2, dudy, dudx = \
        gradient_cartesian(
            u,
            p,
            dy,
            dx
        )

    dvdp2, dvdy, dvdx = \
        gradient_cartesian(
            v,
            p,
            dy,
            dx
        )

    Qx = -(R/p3d) * (
        dudx*dT_dx +
        dvdx*dT_dy
    )

    Qy = -(R/p3d) * (
        dudy*dT_dx +
        dvdy*dT_dy
    )


    print('Qx')
    print(np.nanmin(Qx), np.nanmax(Qx))

    print('Qy')
    print(np.nanmin(Qy), np.nanmax(Qy))

    divQ = np.zeros_like(Qx)

    for kk in range(nz):

        dQydy, dum = gradient_cartesian(
            Qy[kk,:,:],
            dy,
            dx
        )

        dum, dQxdx = gradient_cartesian(
            Qx[kk,:,:],
            dy,
            dx
        )

        divQ[kk,:,:] = (
            dQxdx +
            dQydy
        )

    Qvec_forcing = -2.0 * divQ

    print('cart dTdx')
    print(np.nanmin(dT_dx),np.nanmax(dT_dx))

    print('cart dTdy')
    print(np.nanmin(dT_dy),np.nanmax(dT_dy))

    print('du_dlnp_cart')
    print(np.nanmin(du_dlnp),np.nanmax(du_dlnp))
    
    print('du_dlnp_cart')
    print(np.nanmin(dv_dlnp),np.nanmax(dv_dlnp))

    print('divQ')
    print(np.nanmin(divQ), np.nanmax(divQ))

    print('dTdp')
    print(np.nanmin(dT_dp),np.nanmax(dT_dp))

    print('dzeta_dp')
    print(np.nanmin(dzeta_dp),np.nanmax(dzeta_dp))

    dvortadv_dp = d_dp(vort_adv)
    print('dvortadv_dp')
    print(np.nanmin(dvortadv_dp),np.nanmax(dvortadv_dp))

    print('theta')
    print(np.nanmin(theta),np.nanmax(theta))

    print('dln_theta_dp')
    print(np.nanmin(dln_theta_dp),np.nanmax(dln_theta_dp))

    print("sigma")
    print(np.nanmin(sigma),np.nanmax(sigma))

    print("temp_adv_term")
    print(np.nanmin(temp_adv_term),np.nanmax(temp_adv_term))

    print("vort_adv_term")
    print(np.nanmin(vort_adv_term),np.nanmax(vort_adv_term))

    return (
        forcing,
        vort_adv_term,
        temp_adv_term,
        sutcliffe_trenberth_term,
        Qvec_forcing,
        Qx,
        Qy,
        sigma,
        temp_adv,
        vort_adv
    )

def compute_qg_forcing_latlon(u, v, T, thickness, lat, lon, p, f0, dp, R=287.0, a=6.371e6):
    """
    Compute QG omega equation forcing on a latitude/longitude grid.

    Parameters:
    -----------
    u, v : 3D arrays (nz, ny, nx)
        Geostrophic wind components (m/s)
    T : 3D array
        Temperature (K)
    lat : 1D array (ny)
        Latitude (degrees)
    lon : 1D array (nx)
        Longitude (degrees)
    p : 1D array (nz)
        Pressure (Pa)
    f0 : float
        Reference Coriolis parameter
    dp : float
        Pressure spacing (Pa)
    R : float
        Gas constant (default 287 J/kg/K)
    a : float
        Earth radius (m)

    Returns:
    --------
    forcing: 3D array of RHS of the traditional form of Omega Equation
    vort_adv_term: 3D array of differential vorticity advection term of the traditional form of Omega Equation
    temp_adv_term: 3D array of the temperature advection term of the traditional form of Omega Equation
    sutcliffe_trenberth_term: 3D array of the advection of absolute vertical vorticity by the thermal wind term of the Sutcliffe-Trenberth Omega Equation
    Qvec_forcing: 3D array of the rhs of the Q-vector form of the Omega Equation
    Qx, Qy: 3D arrays of the Q-vectors
    sigma: 3D array of the sigma term in the QG Omega Equations
    """

    lat_rad = np.deg2rad(lat)
    lon_rad = np.deg2rad(lon)

    dphi = np.gradient(lat_rad)        # (ny)
    dlambda = np.gradient(lon_rad)     # (nx)
        
    cosphi = np.cos(lat_rad)

    nz, ny, nx = u.shape

    # Coriolis parameter
    omeg_e = (2*np.pi) / (24*3600)
    fvec = 2.*omeg_e*np.sin(lat_rad)

    # Expand metrics
    #cosphi_2d = cosphi[:, None]
    # 1. Expand to (1, x, 1)
    expanded = np.expand_dims(cosphi, axis=(0, 2)) # Shape: (1, 1, x)
    # 2. Tile to (z, y, x)
    cosphi_2d = np.tile(expanded, (nz, 1, nx)) # Shape: (nz, nx, ny)
    
    # 1. Expand to (1, 1, x)
    expanded2 = np.expand_dims(dlambda, axis=(0, 1)) # Shape: (1, 1, x)
    # 2. Tile to (z, y, x)
    dlambda_3d = np.tile(expanded2, (nz, ny, 1)) # Shape: (nz, ny, nx)

    # 1. Expand to (1, 1, x)
    expanded3 = np.expand_dims(dphi, axis=(0, 2)) # Shape: (1, x, 1)
    # 2. Tile to (z, y, x)
    dphi_3d = np.tile(expanded3, (nz, 1, nx)) # Shape: (nz, ny, nx)   

    expanded4 = np.expand_dims(fvec, axis=(0, 2)) # Shape: (1, 1, x)
    f = np.tile(expanded4, (nz, 1, nx)) # Shape: (nz, nx, ny)
 
    dx_3d = a * cosphi_2d * dlambda_3d
    dy_3d = a * dphi_3d 
    
    dp3d = np.zeros_like(T).astype('f')
    for kk in range(0,nz):
        dp3d[kk,:,:] = dp[kk]

    def d_dp(F):
        dFdp = np.zeros_like(F)

        dFdp[1:-1,:,:] = (F[2:,:,:] - F[:-2,:,:]) / (p[2:,None,None] -p[:-2,None,None])

        dFdp[0,:,:] = (F[1,:,:] - F[0,:,:]) / (p[1] - p[0])

        dFdp[-1,:,:] = (F[-1,:,:] - F[-2,:,:]) / (p[-1] - p[-2])
        
        return dFdp

    def d_dx_centered(f, dx_3d, axis=2):
        """d/dx where x is longitude axis (axis=1). Returns same shape as f."""
        df = np.zeros_like(f)
        # interior points: central difference with local dx (dx varies with lon and lat)
        # dx_2d has shape (nlat, nlon)
        # forward/backward on boundaries
        # central interior
        df[:,:, 1:-1] = (f[:,:, 2:] - f[:,:, :-2]) / (dx_3d[:,:, 2:] + dx_3d[:,:, :-2]) 
        # first column (forward)
        df[:,:, 0] = (f[:,:, 1] - f[:,:, 0]) / dx_3d[:,:, 0]
        # last column (backward)
        df[:,:, -1] = (f[:,:, -1] - f[:,:, -2]) / dx_3d[:,:, -1]
        return df

    def d_dy_centered(f, dy_3d, axis=1):
        """d/dy where y is latitude axis (axis=0). Returns same shape as f."""
        df = np.zeros_like(f)
        # interior central
        # dy is 1D length nlat; expand to (nlat, nlon) by broadcasting
        df[:,1:-1, :] = (f[:,2:, :] - f[:,:-2, :]) / (dy_3d[:,2:, :] + dy_3d[:,:-2, :]) 
        # first row (forward)
        df[:,0, :] = (f[:,1, :] - f[:,0, :]) / dy_3d[:,0, :]
        # last row (backward)
        df[:,-1, :] = (f[:,-1, :] - f[:,-2, :]) / dy_3d[:,-1, :]
        return df

    def laplacian(F):

    	dFdx = d_dx_centered(F,dx_3d)
    	dFdy = d_dy_centered(F,dy_3d)

    	d2Fdx2 = d_dx_centered(dFdx,dx_3d)
    	d2Fdy2 = d_dy_centered(dFdy,dy_3d)

    	return (d2Fdx2 +d2Fdy2)

    def laplacian_old(F, lat, lon):
    	"""
    	Horizontal spherical Laplacian
	
    	Parameters
    	----------
    	F : ndarray (nz, ny, nx)
    	lat : ndarray (ny,)
        	latitude in degrees
    	lon : ndarray (nx,)
        	longitude in degrees
    	"""

    	a = 6371200.0

    	lat_rad = np.deg2rad(lat)
    	lon_rad = np.deg2rad(lon)

    	dphi = np.mean(np.diff(lat_rad))
    	dlambda = np.mean(np.diff(lon_rad))

    	cosphi = np.cos(lat_rad)

    	cosphi_3d = cosphi[None, :, None]
		
		# zonal piece
    	d2_dlambda2 = np.zeros_like(F)
    	d2_dlambda2[:,:,1:-1] = (F[:,:,2:]-2*F[:,:,1:-1]+F[:,:,:-2])/dlambda**2
    	d2_dlambda2[:,:,0] = (F[:,:,2]-2*F[:,:,1]+F[:,:,0])/dlambda**2
    	d2_dlambda2[:,:,-1] = (F[:,:,-1]-2*F[:,:,-2]+F[:,:,-3])/dlambda**2

    	zonal_term = d2_dlambda2 / (a**2 * cosphi_3d**2)

    	# meridional piece
    	dF_dphi = np.gradient(F, dphi, axis=1)

    	mer_flux = cosphi_3d * dF_dphi

    	d_mer_flux_dphi = np.gradient(
        	mer_flux, dphi, axis=1
    	)

    	meridional_term = (
        	d_mer_flux_dphi
        	/ (a**2 * cosphi_3d)
    	)

    	return zonal_term + meridional_term

    def ddlambda(field, dlambda):
        return np.gradient(field, axis=2) / dlambda[None, None, :]

    def ddphi(field, dphi):
        return np.gradient(field, axis=1) / dphi[None, :, None]

    def q_divergence(Qx, Qy, lat, dlambda, dphi, a):
        lat_rad = np.deg2rad(lat)
        cosphi = np.cos(lat_rad)

        dQx_dlambda = ddlambda(Qx, dlambda)
        dQycos_dphi = ddphi(Qy * cosphi[None, :, None], dphi)

        divQ = (
            dQx_dlambda / (a * cosphi[None, :, None])
            + dQycos_dphi / (a * cosphi[None, :, None])
        )

        return divQ
 
  
    dx = a * cosphi_2d * dlambda_3d  
    print('dx')
    print(np.nanmin(dx),np.nanmax(dx))
    
   # --- vorticity ---
    zeta = d_dx_centered(v,dx_3d) - d_dy_centered(u,dy_3d)
    
    # --- gradients ---
    dzeta_dx = d_dx_centered(zeta,dx_3d)
    dzeta_dy = d_dy_centered(zeta+f,dy_3d)

    dT_dx = d_dx_centered(T,dx_3d)
    dT_dy = d_dy_centered(T,dy_3d)
    
    # --- advection ---
    vort_adv = -u * dzeta_dx - v * dzeta_dy
    temp_adv = -u * dT_dx - v * dT_dy

    # --- forcing terms ---
    vort_adv_term = -f0 * d_dp(vort_adv)
   

    p_3d = np.zeros_like(T).astype('f')
    for kk in range(0,nz):
        p_3d[kk,:,:] = p[kk]

    #temp_adv_term = -1.*(R / p_3d) * laplacian(temp_adv,lat,lon)
    temp_adv_term = -1.*(R / p_3d) * laplacian(temp_adv)
    
    theta = T * (100000. / p_3d) ** 0.286
    dln_theta_dp = d_dp(np.log(theta))

    # Compute sigma
    sigma = - (R * T / p_3d) * dln_theta_dp
    
    forcing = vort_adv_term + temp_adv_term
    
    thickness = np.array(thickness).astype('f')
    
    du_dlndp, dv_dlndp = thermal_wind_isobaric_latlon(T, lat, lon, p, R=287.0, Omega=7.2921e-5, a=6371000.0)
    dudp = du_dlndp/p_3d
    dvdp = dv_dlndp/p_3d
    
    print('du_dlndp_ll')
    print(np.nanmin(du_dlndp),np.nanmax(du_dlndp))
    
    print('du_dlndp_ll')
    print(np.nanmin(dv_dlndp),np.nanmax(dv_dlndp))

    # Sutcliffe-Trenberth forcing
    thermalwind_adv = -2.*(dudp * dzeta_dx + dvdp * dzeta_dy)
    sutcliffe_trenberth_term = f0*thermalwind_adv
    
    # Q-vector forcing
    # First derivatives using the same operators used
    # elsewhere in compute_qg_forcing_latlon()

    dudx = d_dx_centered(u,dx_3d)
    dudy = d_dy_centered(u,dy_3d)

    dvdx = d_dx_centered(v,dx_3d)
    dvdy = d_dy_centered(v,dy_3d)

    dTdx = d_dx_centered(T,dx_3d)
    dTdy = d_dy_centered(T,dy_3d)

    Qx = -(R / p_3d) * (dudx * dTdx + dvdx * dTdy)
    Qy = -(R / p_3d) * (dudy * dTdx + dvdy * dTdy)
    
    divQ = q_divergence(Qx, Qy, lat, dlambda, dphi, a)
    Qvec_forcing = -2. * divQ
      
    print('dudx')
    print(np.nanmin(dudx), np.nanmax(dudx))

    print('dvdx')
    print(np.nanmin(dvdx), np.nanmax(dvdx))

    print('dTdx')
    print(np.nanmin(dTdx), np.nanmax(dTdx))
    
    print('divQ')
    print(np.nanmin(divQ), np.nanmax(divQ))

    dvortadv_dp = d_dp(vort_adv)
    print('dvortadv_dp')
    print(np.nanmin(dvortadv_dp),np.nanmax(dvortadv_dp))

    print('theta')
    print(np.nanmin(theta),np.nanmax(theta))

    print('dln_theta_dp')
    print(np.nanmin(dln_theta_dp),np.nanmax(dln_theta_dp))
 
    
    imax = np.nanargmax(np.abs(dudx))

    k, j, i = np.unravel_index(
        imax,
        dudx.shape
    )

    print(k,j,i)
    print(lat[j])
    print(lon[i])
    print(dudx[k,j,i])

    
    k, iy, ix = np.unravel_index(
        np.nanargmax(np.abs(forcing)),
        forcing.shape
    )

    print('level index = ', k)
    print('lat index   = ', iy)
    print('lon index   = ', ix)
    
    print('pressure = ', p[k])
    print('lat      = ', lat[iy])
    print('lon      = ', lon[ix])
    print('value    = ', forcing[k,iy,ix])   

    forcing_no_pole = forcing[:, :-1, :]
    print(np.nanmin(forcing_no_pole))
    print(np.nanmax(forcing_no_pole))

    print('sigma')
    print(np.nanmin(sigma), np.nanmax(sigma))

    print('Qvec')
    print(np.nanmin(Qvec_forcing),
          np.nanmax(Qvec_forcing))

    print('S-T')
    print(np.nanmin(sutcliffe_trenberth_term),
         np.nanmax(sutcliffe_trenberth_term))

    print('temp adv forcing')
    print(np.nanmin(temp_adv_term),
          np.nanmax(temp_adv_term))

    print('vort adv forcing')
    print(np.nanmin(vort_adv_term),
          np.nanmax(vort_adv_term))
    
    return forcing, vort_adv_term, temp_adv_term, sutcliffe_trenberth_term, Qvec_forcing, Qx, Qy, sigma, temp_adv, vort_adv


def compute_qg_HeightTendency_cartesian(
        u, v, T, lats,
        p, f0,
        dx, dy,
        R=287.0):
    """
    Compute QG Geopotential Height Tendency forcing terms
    on a Cartesian grid.

    Parameters
    ----------
    u, v : ndarray (nz, ny, nx)
        Geostrophic wind components (m s-1)

    T : ndarray (nz, ny, nx)
        Temperature (K)

    lats : ndarray (ny,nx)
        Latitude field used only for Coriolis parameter
        and absolute vorticity calculations

    p : ndarray (nz,)
        Pressure levels (Pa)

    f0 : float
        Reference Coriolis parameter (s-1)

    dx, dy : float
        Grid spacing in x and y directions (m)

    R : float
        Gas constant for dry air

    Returns
    -------
    forcing : ndarray
        Total QG height tendency forcing

    vort_adv_term : ndarray
        Vorticity advection contribution

    diff_temp_adv_term : ndarray
        Differential temperature advection contribution

    sigma : ndarray
        Static stability parameter
    """

    import numpy as np

    nz, ny, nx = u.shape

    # ------------------------------------------
    # Pressure array
    # ------------------------------------------
    p3d = np.zeros_like(T).astype('f')

    for kk in range(nz):
        p3d[kk, :, :] = p[kk]

    # ------------------------------------------
    # Derivatives
    # ------------------------------------------
    dTdp, dTdy, dTdx = gradient_cartesian(
        T, p, dy, dx
    )

    # Absolute vorticity
    zeta = np.zeros_like(T).astype('f')

    for kk in range(nz):
        zeta[kk, :, :] = vertical_vorticity_cartesian(
            u[kk, :, :],
            v[kk, :, :],
            lats,
            dx,
            dy,
            1
        )

    # Horizontal gradients of absolute vorticity
    dzetadp, dzetady, dzetadx = gradient_cartesian(
        zeta, p, dy, dx
    )

    # ------------------------------------------
    # Horizontal advection
    # ------------------------------------------
    vort_adv = -u * dzetadx - v * dzetady

    temp_adv = -u * dTdx - v * dTdy

    # ------------------------------------------
    # Potential temperature and sigma
    # ------------------------------------------
    theta = T * (100000.0 / p3d) ** 0.286

    dln_theta_dp, dum1, dum2 = gradient_cartesian(
        np.log(theta), p, dy, dx
    )

    sigma = -(R * T / p3d) * dln_theta_dp

    # ------------------------------------------
    # QG Height Tendency Equation terms
    # ------------------------------------------
    tcoef = (R * (f0 ** 2.0)) / (sigma * p3d)

    diff_temp_adv_term, dum1, dum2 = gradient_cartesian(
        -tcoef * temp_adv,
        p,
        dy,
        dx
    )

    vort_adv_term = f0 * vort_adv

    forcing = vort_adv_term + diff_temp_adv_term

    return (
        forcing,
        vort_adv_term,
        diff_temp_adv_term,
        sigma,
        temp_adv,
        vort_adv
    )

def compute_qg_HeightTendency_latlon(u, v, T, lat, lon, p, f0, dp, R=287.0, a=6.371e6):
    """
    Compute QG Height Tendency equation terms on a latitude/longitude grid.

    Parameters:
    -----------
    u, v : 3D arrays (nz, ny, nx)
        Geostrophic wind components (m/s)
    T : 3D array
        Temperature (K)
    lat : 1D array (ny)
        Latitude (degrees)
    lon : 1D array (nx)
        Longitude (degrees)
    p : 1D array (nz)
        Pressure (Pa)
    f0 : float
        Reference Coriolis parameter
    dp : float
        Pressure spacing (Pa)
    R : float
        Gas constant (default 287 J/kg/K)
    a : float
        Earth radius (m)

    Returns:
    --------
    forcing: 3D array of RHS of the traditional form of Omega Equation
    vort_adv_term: 3D array of differential vorticity advection term of the traditional form of Omega Equation
    temp_adv_term: 3D array of the temperature advection term of the traditional form of Omega Equation
    sutcliffe_trenberth_term: 3D array of the advection of absolute vertical vorticity by the thermal wind term of the Sutcliffe-Trenberth Omega Equation
    Qvec_forcing: 3D array of the rhs of the Q-vector form of the Omega Equation
    Qx, Qy: 3D arrays of the Q-vectors
    sigma: 3D array of the sigma term in the QG Omega Equations
    """

    lat_rad = np.deg2rad(lat)
    lon_rad = np.deg2rad(lon)

    dphi = np.gradient(lat_rad)        # (ny)
    dlambda = np.gradient(lon_rad)     # (nx)
        
    cosphi = np.cos(lat_rad)

    nz, ny, nx = u.shape

    # Coriolis parameter
    omeg_e = (2*np.pi) / (24*3600)
    fvec = 2.*omeg_e*np.sin(lat_rad)

    # Expand metrics
    #cosphi_2d = cosphi[:, None]
    # 1. Expand to (1, x, 1)
    expanded = np.expand_dims(cosphi, axis=(0, 2)) # Shape: (1, 1, x)
    # 2. Tile to (z, y, x)
    cosphi_2d = np.tile(expanded, (nz, 1, nx)) # Shape: (nz, nx, ny)
    
    # 1. Expand to (1, 1, x)
    expanded2 = np.expand_dims(dlambda, axis=(0, 1)) # Shape: (1, 1, x)
    # 2. Tile to (z, y, x)
    dlambda_3d = np.tile(expanded2, (nz, ny, 1)) # Shape: (nz, ny, nx)

    # 1. Expand to (1, 1, x)
    expanded3 = np.expand_dims(dphi, axis=(0, 2)) # Shape: (1, x, 1)
    # 2. Tile to (z, y, x)
    dphi_3d = np.tile(expanded3, (nz, 1, nx)) # Shape: (nz, ny, nx)   

    expanded4 = np.expand_dims(fvec, axis=(0, 2)) # Shape: (1, 1, x)
    f = np.tile(expanded4, (nz, 1, nx)) # Shape: (nz, nx, ny)

    dx_3d = a * cosphi_2d * dlambda_3d
    dy_3d = a * dphi_3d 
    
    dp3d = np.zeros_like(T).astype('f')
    for kk in range(0,nz):
        dp3d[kk,:,:] = dp[kk]

    def d_dp(F):
        dFdp = np.zeros_like(F)

        dFdp[1:-1,:,:] = (F[2:,:,:] - F[:-2,:,:]) / (p[2:,None,None] -p[:-2,None,None])

        dFdp[0,:,:] = (F[1,:,:] - F[0,:,:]) / (p[1] - p[0])

        dFdp[-1,:,:] = (F[-1,:,:] - F[-2,:,:]) / (p[-1] - p[-2])
        
        return dFdp

    def d_dx_centered(f, dx_3d, axis=2):
        """d/dx where x is longitude axis (axis=1). Returns same shape as f."""
        df = np.zeros_like(f)
        # interior points: central difference with local dx (dx varies with lon and lat)
        # dx_2d has shape (nlat, nlon)
        # forward/backward on boundaries
        # central interior
        df[:,:, 1:-1] = (f[:,:, 2:] - f[:,:, :-2]) / (dx_3d[:,:, 2:] + dx_3d[:,:, :-2]) 
        # first column (forward)
        df[:,:, 0] = (f[:,:, 1] - f[:,:, 0]) / dx_3d[:,:, 0]
        # last column (backward)
        df[:,:, -1] = (f[:,:, -1] - f[:,:, -2]) / dx_3d[:,:, -1]
        return df

    def d_dy_centered(f, dy_3d, axis=1):
        """d/dy where y is latitude axis (axis=0). Returns same shape as f."""
        df = np.zeros_like(f)
        # interior central
        # dy is 1D length nlat; expand to (nlat, nlon) by broadcasting
        df[:,1:-1, :] = (f[:,2:, :] - f[:,:-2, :]) / (dy_3d[:,2:, :] + dy_3d[:,:-2, :]) 
        # first row (forward)
        df[:,0, :] = (f[:,1, :] - f[:,0, :]) / dy_3d[:,0, :]
        # last row (backward)
        df[:,-1, :] = (f[:,-1, :] - f[:,-2, :]) / dy_3d[:,-1, :]
        return df

  
    p_3d = np.zeros_like(T).astype('f')
    for kk in range(0,nz):
        p_3d[kk,:,:] = p[kk]
   
   # --- vorticity ---
    zeta = d_dx_centered(v,dx_3d) - d_dy_centered(u,dy_3d)

    # --- gradients ---
    dzeta_dx = d_dx_centered(zeta,dx_3d)
    dzeta_dy = d_dy_centered(zeta+f,dy_3d)

    dT_dx = d_dx_centered(T,dx_3d)
    dT_dy = d_dy_centered(T,dy_3d)

    # --- advection ---
    vort_adv = -u * dzeta_dx - v * dzeta_dy
    temp_adv = -u * dT_dx - v * dT_dy

    theta = T * (100000. / p_3d) ** 0.286
    dln_theta_dp = d_dp(np.log(theta))

    # --- sigma ---
    sigma = - (R * T / p_3d) * dln_theta_dp
   
    # --- forcing terms ---
    tcoef = (R * (f0**2))/(sigma*p_3d)
    diff_temp_adv_term = d_dp(-tcoef*temp_adv)
    vort_adv_term = f0*vort_adv
    
    forcing = diff_temp_adv_term + vort_adv_term

    return forcing, vort_adv_term, diff_temp_adv_term, sigma, temp_adv, vort_adv

def compute_deformation_cartesian(u, v, dx, dy):
    """
    Compute deformation components and vorticity on a Cartesian grid.

    Parameters
    ----------
    u, v : 2D arrays
        Cartesian wind components (m s-1)

    dx : float
        Grid spacing in x direction (m)

    dy : float
        Grid spacing in y direction (m)

    Returns
    -------
    dict containing:

        du_dx : zonal derivative of u
        du_dy : meridional derivative of u
        dv_dx : zonal derivative of v
        dv_dy : meridional derivative of v

        A : stretching deformation
            du/dx - dv/dy

        B : shearing deformation
            du/dy + dv/dx

        D : total deformation
            sqrt(A**2 + B**2)

        zeta : relative vorticity
            dv/dx - du/dy

    Units are s^-1.
    """

    import numpy as np

    # First derivatives
    du_dy, du_dx = gradient_cartesian(u, dy, dx)
    dv_dy, dv_dx = gradient_cartesian(v, dy, dx)

    # Stretching deformation
    A = du_dx - dv_dy

    # Shearing deformation
    B = du_dy + dv_dx

    # Total deformation
    D = np.sqrt(A**2 + B**2)

    # Relative vorticity
    zeta = dv_dx - du_dy

    return {
        "du_dx": du_dx,
        "du_dy": du_dy,
        "dv_dx": dv_dx,
        "dv_dy": dv_dy,
        "A": A,
        "B": B,
        "D": D,
        "zeta": zeta,
    }

def compute_deformation_latlon(u, v, lat, lon):
    """
    Compute deformation components and vorticity from 2D winds.

    Parameters
    ----------
    u, v : xarray.DataArray or numpy.ndarray
        Eastward (u) and northward (v) wind components.
        Expected shape: (lat, lon) or DataArray with dims ('lat','lon').
    lat, lon : 1D arrays (degrees)
        Latitude and longitude coordinates (degrees).
        lat should be increasing or decreasing consistently.

    Returns
    -------
    dict of xarray.DataArray or numpy.ndarray:
        'du_dx', 'du_dy', 'dv_dx', 'dv_dy', 'A' (stretching),
        'B' (shearing), 'D' (total deformation), 'zeta' (relative vorticity).
        Units: 1/s (assuming u,v in m/s and lat/lon in degrees).
    """

    import numpy as np
    import xarray as xr
    import matplotlib.pyplot as plt

    R_earth = 6371000.0

    # Convert inputs to xarray DataArray for convenient coords if not already
    is_xr = isinstance(u, xr.DataArray) and isinstance(v, xr.DataArray)
    if not is_xr:
        u = xr.DataArray(u, dims=("lat", "lon"))
        v = xr.DataArray(v, dims=("lat", "lon"))

    # Ensure lat/lon arrays are xarray Coordinates
    lat = np.asarray(lat)
    lon = np.asarray(lon)
    nlat = lat.size
    nlon = lon.size

    # convert degrees -> radians for spacing computation
    lat_rad = np.deg2rad(lat)
    lon_rad = np.deg2rad(lon)

    # meridional spacing (dy) in meters: depends on lat spacing
    # dy is length nlat-1 between grid cell centers; we'll build an array of length nlat
    # using differences between adjacent latitudes
    dlat = np.gradient(lat_rad)   # radians, length nlat
    dy = R_earth * dlat          # meters, length nlat

    # zonal spacing (dx) in meters depends on latitude (circumference cos(lat))
    dlon = np.gradient(lon_rad)  # radians, length nlon
    # dx per lat: for each latitude index i, dx_i is R * cos(lat_i) * dlon_j
    # We'll compute dx as 2D via outer product
    coslat = np.cos(lat_rad)     # length nlat
    # dx as 1D as function of lon (if lon spacing uniform) or 2D:
    # Build 1D dlon (varies with lon) and then make dx_2d = R * coslat[:,None] * dlon[None,:]
    dx_1d = R_earth * dlon       # length nlon in meters (at equator)
    dx_2d = np.outer(coslat * R_earth, dlon)  # shape (nlat, nlon), meters

    # For derivatives we want arrays of spacing consistent with np.gradient:
    # We'll compute derivatives with central diffs explicitly to allow different spacing per cell.

    # Grab numpy arrays for arithmetic
    u_arr = u.values
    v_arr = v.values

    # define helper to compute d/dy (axis=0) with variable dy (length nlat)
    def ddx_central(f, axis=1):
        """d/dx where x is longitude axis (axis=1). Returns same shape as f."""
        df = np.zeros_like(f)
        # interior points: central difference with local dx (dx varies with lon and lat)
        # dx_2d has shape (nlat, nlon)
        # forward/backward on boundaries
        # central interior
        df[:, 1:-1] = (f[:, 2:] - f[:, :-2]) / (dx_2d[:, 2:] + dx_2d[:, :-2]) * 2.0
        # first column (forward)
        df[:, 0] = (f[:, 1] - f[:, 0]) / dx_2d[:, 0]
        # last column (backward)
        df[:, -1] = (f[:, -1] - f[:, -2]) / dx_2d[:, -1]
        return df

    def ddy_central(f, axis=0):
        """d/dy where y is latitude axis (axis=0). Returns same shape as f."""
        df = np.zeros_like(f)
        # interior central
        # dy is 1D length nlat; expand to (nlat, nlon) by broadcasting
        dy_2d = dy[:, None]  # shape (nlat,1)
        df[1:-1, :] = (f[2:, :] - f[:-2, :]) / (dy_2d[2:, :] + dy_2d[:-2, :]) * 2.0
        # first row (forward)
        df[0, :] = (f[1, :] - f[0, :]) / dy_2d[0, :]
        # last row (backward)
        df[-1, :] = (f[-1, :] - f[-2, :]) / dy_2d[-1, :]
        return df

    du_dx = ddx_central(u_arr, axis=1)
    du_dy = ddy_central(u_arr, axis=0)
    dv_dx = ddx_central(v_arr, axis=1)
    dv_dy = ddy_central(v_arr, axis=0)

    # deformation components
    A = du_dx - dv_dy                 # stretching
    B = du_dy + dv_dx                 # shearing
    D = np.sqrt(A**2 + B**2)          # total deformation

    # relative vorticity (dv/dx - du/dy)
    zeta = dv_dx - du_dy

    # wrap results as xarray DataArrays with coords if input was xarray
    coords = {"lat": lat, "lon": lon}
    result = {
        "du_dx": xr.DataArray(du_dx, dims=("lat", "lon"), coords=coords),
        "du_dy": xr.DataArray(du_dy, dims=("lat", "lon"), coords=coords),
        "dv_dx": xr.DataArray(dv_dx, dims=("lat", "lon"), coords=coords),
        "dv_dy": xr.DataArray(dv_dy, dims=("lat", "lon"), coords=coords),
        "A": xr.DataArray(A, dims=("lat", "lon"), coords=coords),
        "B": xr.DataArray(B, dims=("lat", "lon"), coords=coords),
        "D": xr.DataArray(D, dims=("lat", "lon"), coords=coords),
        "zeta": xr.DataArray(zeta, dims=("lat", "lon"), coords=coords),
    }

    return result


# -------------------------
# Example usage with xarray:
# -------------------------
if __name__ == "__main__":
    # Example: load a NetCDF (u,v) from file (replace with your filename/var names)
    # ds = xr.open_dataset("analysis.nc")
    # u = ds['u10']  # or ds['ua'] etc.
    # v = ds['v10']
    # lat = ds['lat'].values
    # lon = ds['lon'].values

    # For demonstration, create a synthetic wind field:
    lat = np.linspace(-60, 60, 121)
    lon = np.linspace(0, 359, 360)
    Lon, Lat = np.meshgrid(lon, lat)
    # simple rotational flow example (solid-body rotation around pole) in m/s
    omega = 1e-5  # s^-1
    # convert lat/lon to meters in local approx (simple demo)
    x = R_earth * np.deg2rad(Lon) * np.cos(np.deg2rad(Lat))
    y = R_earth * np.deg2rad(Lat)
    u_demo = -omega * y  # eastward
    v_demo =  omega * x  # northward

    # compute
    results = compute_deformation(u_demo, v_demo, lat, lon)

    # quick plot of total deformation
    plt.figure(figsize=(10,4))
    ax = plt.gca()
    im = results['D'].plot(ax=ax, cmap='viridis')  # xarray plotting; won't set colors explicitly per tool rules
    ax.set_title("Total deformation D (s$^{-1}$)")
    plt.show()

    # print stats
    print("D min/max:", float(results['D'].min()), float(results['D'].max()))
    print("zeta min/max:", float(results['zeta'].min()), float(results['zeta'].max()))


def find_tropopause(z, T):
    """
    Parameters
    ----------
    z : altitude (km)
    T : temperature (degC)

    Returns
    -------
    tropopause altitude (km)
    """

    # sort upward
    idx = np.argsort(z)
    z = z[idx]
    T = T[idx]

    # lapse rate (K/km)
    lapse = -np.gradient(T, z)

    for i in range(len(z)):

        if lapse[i] <= 2.0:

            # points within 2 km above
            mask = (z >= z[i]) & (z <= z[i] + 2.0)

            if np.any(mask):

                mean_lapse = np.mean(lapse[mask])

                if mean_lapse <= 2.0:
                    return z[i]

    return np.nan

def regrid_latlon2cartesian(lats,lons,field,dx,dy,cenlat,cenlon):
    from pyproj import Proj
    from pyproj import Transformer
    from scipy.interpolate import griddata

    # --------------------------------------------------
    # Input data
    # --------------------------------------------------
    # lat: (ny,nx) latitude in degrees
    # lon: (ny,nx) longitude in degrees
    # field: (ny,nx) meteorological field
    # dx, dy: grid spacing, in meters


    # --------------------------------------------------
    # Define projection
    # --------------------------------------------------
    proj = Proj(
        proj='lcc',
        lat_1=30,
        lat_2=60,
        lat_0=cenlat,
        lon_0=cenlon,
        datum='WGS84'
    )

    # Convert lat/lon to projected x,y coordinates
    x, y = proj(lons, lats)

    # --------------------------------------------------
    # Create uniform Cartesian grid
    # --------------------------------------------------
    #dx = 25000.0      # 25 km
    #dy = 25000.0

    x_new = np.arange(x.min(), x.max() + dx, dx)
    y_new = np.arange(y.min(), y.max() + dy, dy)

    X_new, Y_new = np.meshgrid(x_new, y_new)

    # --------------------------------------------------
    # Interpolate field
    # --------------------------------------------------
    field_cart = griddata(
        (np.asarray(x).ravel(),
         np.asarray(y).ravel()),
         np.asarray(field).ravel(),
         (X_new, Y_new),
         method='linear'
    )
    
    transformer = Transformer.from_proj(
        proj,
        "epsg:4326",
        always_xy=True
    )

    lon_cart, lat_cart = transformer.transform(
        X_new,
        Y_new
    )

    return field_cart, X_new, Y_new, lat_cart, lon_cart

from scipy.interpolate import RegularGridInterpolator

def setup_cartesian_regridder(lat2d, lon2d, dx, dy, plot_region, cenlat, cenlon):

    from pyproj import Proj, Transformer
    import numpy as np

    lat1d = lat2d[:,0]
    lon1d = lon2d[0,:]

    if ( (plot_region == 'ARCTIC') or (plot_region == 'NHEM') ):
        proj = Proj(
            proj='stere',
            lat_0=cenlat,
            lon_0=cenlon,
            lat_ts=70,
            datum='WGS84'
        )
    else:
        proj = Proj(
            proj='lcc',
            lat_1=30,
            lat_2=60,
            lat_0=cenlat,
            lon_0=cenlon,
            datum='WGS84'
        )
        
    x_src, y_src = proj(lon2d, lat2d)

    if plot_region == 'CONUS':
        mask = (
            (lon2d >= -140.) &
            (lon2d <= -60.) &
            (lat2d >= 20.) &
            (lat2d <= 60.)
        )
    elif plot_region == 'NAMERICA':
        mask = (
            (lon2d >= -170.) &
            (lon2d <= -40.) &
            (lat2d >= 15.) &
            (lat2d <= 80.)
        )
    elif plot_region == 'NHEM':
        mask = (
            lat2d >= 20.
        )
    elif plot_region == 'ARCTIC':
        mask = (
            lat2d >= 45.
        )
    else:
        mask = np.isfinite(lat2d)
 

    xmin = np.nanmin(x_src[mask])
    xmax = np.nanmax(x_src[mask])

    ymin = np.nanmin(y_src[mask])
    ymax = np.nanmax(y_src[mask])

    x_new = np.arange(xmin, xmax+dx, dx)
    y_new = np.arange(ymin, ymax+dy, dy)

    X_new, Y_new = np.meshgrid(x_new, y_new)

    transformer = Transformer.from_proj(
        proj,
        "epsg:4326",
        always_xy=True
    )

    lon_cart, lat_cart = transformer.transform(
        X_new,
        Y_new
    )

    from pyproj import Proj
    factors = proj.get_factors(lon_cart,lat_cart)
    m = factors.parallel_scale
    n = factors.meridional_scale
    print("Parallel map factors:",np.nanmin(m),np.nanmax(m))
    print("Meridional map factors:",np.nanmin(n),np.nanmax(n))
    
    regridder = {
        "lat1d": lat1d,
        "lon1d": lon1d,
        "lat_cart": lat_cart,
        "lon_cart": lon_cart,
        "interp_pts": np.column_stack(
            (
                lat_cart.ravel(),
                lon_cart.ravel()
            )
        ),
        "X": X_new,
        "Y": Y_new
}

    return regridder

def apply_cartesian_regridder(field,regridder):

    from scipy.interpolate import RegularGridInterpolator
    import numpy as np

    field_np = np.asarray(field)

    interp = RegularGridInterpolator(
        (regridder["lat1d"],
         regridder["lon1d"]),
        field_np,
        method='linear',
        bounds_error=False,
        fill_value=None
    )

    field_cart = interp(
        regridder["interp_pts"]
    )


    field_cart = interp(regridder["interp_pts"])


    return field_cart.reshape(
        regridder["lat_cart"].shape
    )
