# plot_era5_fields_archived.py
# 
# Download and plots ERA5 fields from netcdf files
#
# Steven Cavallo
# May 2026
from dataclasses import field
import os
import sys, datetime, time
import xarray as xr
import urllib.request
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import cartopy.feature as cfeature
import numpy as np
from scipy import ndimage

import weather_modules as wm
import utilities_modules as um
from mstats import *
####################################################
# User Options
####################################################
# Define GFS file parameters
era5_path = '/Users/scavallo/Documents/Work/Research/Students/Will_Durbin/ERA5/era5_pres_and_sfc_2026012506_2026012506.nc'
#era5_path = '/Users/scavallo/Documents/Work/Research/Students/Will_Durbin/ERA5/era5_pres_and_sfc_2026012406_2026012406.nc'
analysis_time = '2026012506'
time_index = 0
forecast_hour = '000'
dx = 20000. # x grid spacing in meters
dy = 20000. # y grid spacing in meters

# Custom options
overlay_windbarbs = True
plot_region = 'CONUS' # CONUS, NAMERICA, ARCTIC, or NHEM
plot_circular = False # If True, then the plot will be circular (only works for ARCTIC region)
plot_pressure_levels = [700,500,900] #[main_level, upper_level, lower_level] 
windbarb_pressure_level = 700 # If overlay_windbarbs = True, then this is the pressure level for wind barbs that are plotted
barb_interval = 20 # interval for wind barbs; only used if overlay_windbarbs = True
num_smoothing_iterations = 1 # Number of smoothings passes to make field more synoptic-scale
Lsmooth = 200 # Smoothing length scale in km
smoothing_level = Lsmooth/(dx/1000.) # sigma = sigma = number of grid points; if dx is 20 km, this is equivalent to 100 km smoothing
title_fontsize = 14
label_fontsize = 14
contour_fontsize = 10

imagedir = '/Users/scavallo/Documents/scripts/python_scripts/images/'
#imagedir = '/Users/scavallo/Documents/Work/Research/Students/Will_Durbin/images/'
#figname_prefix = f"gfs_700t_700ghgt_cart_" 
#figname_prefix = f"gfs_1000ghgt_500ghgt_cart_"
#figname_prefix = f"gfs_850temperature_850wind_cart_"
#figname_prefix = f"gfs_deformation_850mb_cart_"
#figname_prefix = f"gfs_frontogenesis_700mb_cart_"
#figname_prefix = f"gfs_1000:500thickness_cart_"
#figname_prefix = f"gfs_850hPaTemp_cart_"
#figname_prefix = f"gfs_700hPa_ghgt_temp_wind_cart_"
#figname_prefix = f"gfs_qomegaTraditional_700mb_cart_"
#figname_prefix = f"gfs_qomegaSutcliffeTrenberth_650mb_cart_"
#figname_prefix = f"gfs_qomegaQvec_700mb_cart_"
#figname_prefix = f"gfs_qheighttendency_500mb_cart_"
#figname_prefix = f"gfs_500ghgt_slp_cart_"
#figname_prefix = f"era5_850tadv_temp_cart_"
#figname_prefix = f"era5_qgstaticstability_850mb_cart_"
figname_prefix = "test_cartesian_regrid_"

# Generally do not change the setting below
#proj_latlon = [45. , -100.] # Do not change 

plot_option = 14 # 0 [not currently an option]
                # 1 for 500 mb heights, 
                # 2 for 500 and 1000 mb heights, 
                # 3 for 1000:500 mb thickness; 
                # 4 for slp and 500 hPa heights, 
                # 5 for slp and windbarbs
                # 6 for 2-m temperature contours and windbarbs
                # 7 for plot_pressure_levels[0] temperature contours and windbarbs
                # 8 for plot_pressure_levels[0] height contours and windbarbs
                # 9 for plot_pressure_levels[0] mb vorticity fill and windbarbs
                # 10 for 700 mb vorticity fill and 1000:500 mb thickness
                # 11 for plot_pressure_levels[0] temperature fill and wind barbs
                # 12 for 700 mb temperature and geopotential height contours
                # 13 for Deformation
                # 14 for Frontogenesis (needs Metpy to be installed!)
                # 15 QG Omega forcings from traditional form of QG Omega equation
                # 16 QG Omega forcings from Sutcliffe-Trenberth form of QG Omega equation
                # 17 QG Omega forcings from Q-vector form of QG Omega equation
                # 18 QG Height Tendency forcings
                # 19 for temperature advection at plot_pressure_levels[0] with temperature contours and windbarbs
                # 20 for the static stability term of QG equations

####################################################
# End of User options
####################################################   
figname = figname_prefix + analysis_time + '_f' + str(forecast_hour)
print(figname)

if  ( (plot_region == 'CONUS') or (plot_region == 'NAMERICA') ):
    proj_latlon = [45. , -100.]
elif ( (plot_region == 'ARCTIC')  or (plot_region == 'NHEM') ):
    proj_latlon = [90. , 270.]

# ---- ERA5 FILE ----
dataset = xr.open_dataset(era5_path)
dataset = dataset.sortby("latitude")
# If multiple times exist, select one:
#dataset = dataset.isel(time=time_index)
                    

if plot_option == 14:
    import metpy.calc as mpcalc
    from metpy.units import units



if plot_option == 1:
    plot_pressure_levels = [500,500,500]
    windbarb_pressure_level = 500
    overlay_windbarbs = True
elif plot_option == 2:
    plot_pressure_levels = [500,500,1000]
    windbarb_pressure_level = 500
    overlay_windbarbs = False
elif plot_option == 3:
    plot_pressure_levels = [500,1000,500]
    windbarb_pressure_level = 500
elif plot_option == 4:
    plot_pressure_levels = [500,1000,500]
    windbarb_pressure_level = 500
elif plot_option == 5:
    aa = 0
elif plot_option == 6:  
    aa = 0
elif plot_option == 7:
    #plot_pressure_levels = [850,1000,500]
    #windbarb_pressure_level = 850
    overlay_windbarbs = True
    windbarb_pressure_level = plot_pressure_levels[0]
elif plot_option == 8:
    overlay_windbarbs = True
    windbarb_pressure_level = plot_pressure_levels[0]
elif plot_option == 9:
    #plot_pressure_levels = [500,1000,500]
    #windbarb_pressure_level = 500
    windbarb_pressure_level = plot_pressure_levels[0]
elif plot_option == 10:
    #plot_pressure_levels = [500,1000,500]   
    #windbarb_pressure_level = 500 
    plot_pressure_levels = [700,1000,500]   
    windbarb_pressure_level = 700 
elif plot_option == 11:
    #plot_pressure_levels = [700,1000,500]
    #windbarb_pressure_level = 700
    overlay_windbarbs = True
    windbarb_pressure_level = plot_pressure_levels[0]
elif plot_option == 12:
    plot_pressure_levels = [700,700,500]
    windbarb_pressure_level = 700
elif plot_option == 13:
    plot_pressure_levels = plot_pressure_levels #[700,700,500]
    #windbarb_pressure_level = 700
elif plot_option == 14:
    overlay_windbarbs = True
elif plot_option == 15:
    plot_pressure_levels = [700,500,500]
    windbarb_pressure_level = 700
elif plot_option == 16:
    plot_pressure_levels = [700,1000,500]
    windbarb_pressure_level = 700
elif plot_option == 17:
    plot_pressure_levels = [700,500,500]
    windbarb_pressure_level = 700
elif plot_option == 18:
    plot_pressure_levels = [500,500,500]
    windbarb_pressure_level = 500
elif plot_option == 19:
    #plot_pressure_levels = [700,500,500]
    windbarb_pressure_level = plot_pressure_levels[0]
elif plot_option == 20:
    #plot_pressure_levels = [700,500,500]
    windbarb_pressure_level = plot_pressure_levels[0]
else:
    print("Invalid plot_option")
    exit()

pressure_level_options = np.array(plot_pressure_levels).astype(int) 

# Extract the variables needed for plotting
lons = dataset['longitude']
lats = dataset['latitude']
if lats[0] > lats[-1]:
    dataset = dataset.sortby('latitude')
    lats = dataset['latitude']
X,Y = np.meshgrid(lons, lats) 
# Pressure levels (ERA5 uses "level" in hPa)
heights_mainlevel = dataset['z'].sel(pressure_level=pressure_level_options[0]).squeeze() / 9.81
heights_upperlevel = dataset['z'].sel(pressure_level=pressure_level_options[1]).squeeze() / 9.81
heights_lowerlevel = dataset['z'].sel(pressure_level=pressure_level_options[2]).squeeze() / 9.81

temps_mainlevel = dataset['t'].sel(pressure_level=pressure_level_options[0]).squeeze()
temps_upperlevel = dataset['t'].sel(pressure_level=pressure_level_options[1]).squeeze()
temps_lowerlevel = dataset['t'].sel(pressure_level=pressure_level_options[2]).squeeze()

u_wind = dataset['u'].sel(pressure_level=windbarb_pressure_level).squeeze()
v_wind = dataset['v'].sel(pressure_level=windbarb_pressure_level).squeeze()

t2m = dataset['t2m'].squeeze()     
slp_in = dataset['msl'].squeeze() / 100.
if( (plot_option == 5) or (plot_option == 6) ):
    del u_wind, v_wind
    u_wind = dataset['u10'].squeeze()
    v_wind = dataset['v10'].squeeze()


#absv_mainlevel = wm.vertical_vorticity_latlon(u, v, lats, lons, abs_opt)

#relv_mainlevel = dataset['vo'].sel(pressure_level=pressure_level_options[0]) 
omeg_e = (2*np.pi) / (24*3600)
f = 2.*omeg_e*np.sin(np.deg2rad(Y))
#absv_mainlevel = (relv_mainlevel + f)*1e5

relv_mainlevel = dataset['vo'].sel(pressure_level=pressure_level_options[0]).squeeze()
absv_mainlevel = (relv_mainlevel + f)*1e5

thickness = heights_lowerlevel-heights_upperlevel

print("Starting regridding to Cartesian grid...")
regridder = wm.setup_cartesian_regridder(
    Y,
    X,
    dx,
    dy,
    plot_region,
    proj_latlon[0],
    proj_latlon[1]
)

X_cart   = regridder["X"]
Y_cart   = regridder["Y"]
lat_cart = regridder["lat_cart"]
lon_cart = regridder["lon_cart"]

print("X_cart.shape:", X_cart.shape)
print("Lon cart min/max:", np.nanmin(lon_cart), np.nanmax(lon_cart))
print("Lat cart min/max:", np.nanmin(lat_cart), np.nanmax(lat_cart))


temps_mainlevel = wm.apply_cartesian_regridder(temps_mainlevel,regridder)
temps_upperlevel = wm.apply_cartesian_regridder(temps_upperlevel,regridder)
temps_lowerlevel = wm.apply_cartesian_regridder(temps_lowerlevel,regridder)
heights_mainlevel = wm.apply_cartesian_regridder(heights_mainlevel,regridder)
heights_upperlevel = wm.apply_cartesian_regridder(heights_upperlevel,regridder)
heights_lowerlevel = wm.apply_cartesian_regridder(heights_lowerlevel,regridder)

u_wind = wm.apply_cartesian_regridder(u_wind,regridder)
v_wind = wm.apply_cartesian_regridder(v_wind,regridder)
slp_in = wm.apply_cartesian_regridder(slp_in,regridder)
t2m = wm.apply_cartesian_regridder(t2m,regridder)
absv_mainlevel = wm.apply_cartesian_regridder(absv_mainlevel,regridder)
relv_mainlevel = wm.apply_cartesian_regridder(relv_mainlevel,regridder) 
thickness = wm.apply_cartesian_regridder(thickness,regridder)

if plot_option == 14:
    level = plot_pressure_levels[0] * units.hPa
    theta = mpcalc.potential_temperature(level, temps_mainlevel* units.kelvin)
    # MetPy expects dx,dy compatible with the data grid; broadcast if needed
    # (Common case: theta/u/v are (..., y, x))
    # fronto units: K / (m * s)
    fronto = mpcalc.frontogenesis(theta, u_wind* units("m/s"), v_wind* units("m/s"), dx=dx* units.meter, dy=dy* units.meter, x_dim=-1, y_dim=-2)
    #fronto = mpcalc.frontogenesis(theta, u, v, latitude=lats, longitude=lons, x_dim=-1, y_dim=-2)
    # Convert to standard units for plotting
    fronto = np.array(fronto)
    fronto_unit = fronto*1000*3600*300

    for ii in range(0,num_smoothing_iterations): 
        fronto_unit = ndimage.gaussian_filter(fronto_unit,smoothing_level)

print("Finished regridding to Cartesian grid.")

f = 2.*omeg_e*np.sin(np.deg2rad(lat_cart))

if ( (plot_option == 15) or (plot_option == 16) or (plot_option == 17) or (plot_option == 20) ):
    f0 = 2.*omeg_e*np.sin(np.deg2rad(45.))
    nlat_tup = np.shape(np.array(lats))
    nlon_tup = np.shape(np.array(lons))
    phPa = dataset['pressure_level']
    p = phPa*100.
    parr = np.array(p).astype('f')
    nz_tup = np.shape(parr)
    nz = int(nz_tup[0])
    nlat = int(nlat_tup[0])
    nlon = int(nlon_tup[0])
    print(nz,nlat,nlon)

    p3d = np.zeros((nz,nlat,nlon))

    for kk in range(0,nz):
        p3d[kk,:,:] = parr[kk]

    dp = np.gradient(parr)

    dp3d = np.zeros_like(p3d).astype('f')
    for kk in range(0,nz):
        dp3d[kk,:,:] = dp[kk]

    uin = np.array(dataset['u']).squeeze()
    vin = np.array(dataset['v']).squeeze()
    tin = np.array(dataset['t']).squeeze()

    nz = uin.shape[0]

    u_cart_3d = []
    v_cart_3d = []
    T_cart_3d = []

    for kk in range(nz):

        utmp = wm.apply_cartesian_regridder(uin[kk,:,:],regridder)
        vtmp = wm.apply_cartesian_regridder(vin[kk,:,:],regridder)
        ttmp = wm.apply_cartesian_regridder(tin[kk,:,:],regridder)

        u_cart_3d.append(utmp)
        v_cart_3d.append(vtmp)
        T_cart_3d.append(ttmp)

    u_cart_3d = np.array(u_cart_3d)
    v_cart_3d = np.array(v_cart_3d)
    T_cart_3d = np.array(T_cart_3d)

    forcing, vort_adv_term, temp_adv_term, sutcliffe_trenberth_term, Qvec_term, Qx, Qy, sigma, temp_adv, vort_adv = wm.compute_qg_forcing_cartesian(
        u_cart_3d,
        v_cart_3d,
        T_cart_3d,
        lat_cart,
        f0,
        parr,
        dx,
        dy
    )
    zindex = np.where(phPa == pressure_level_options[0])

    print("Forcing immediately after return:")
    print(np.nanmin(forcing),np.nanmax(forcing))

    forcing_level = forcing[zindex,:,:].squeeze()
    vortadv_term_level = vort_adv_term[zindex,:,:].squeeze()
    tempadv_term_level = temp_adv_term[zindex,:,:].squeeze()
    sutcliffe_trenberth_term_level = sutcliffe_trenberth_term[zindex,:,:].squeeze()
    Qvec_term_level = Qvec_term[zindex,:,:].squeeze()
    sigma_level = sigma[zindex,:,:].squeeze()
    Qx_level = Qx[zindex,:,:].squeeze()
    Qy_level = Qy[zindex,:,:].squeeze()

    j,i = np.unravel_index(np.nanargmax(forcing_level),forcing_level.shape)
    print(lat_cart[j,i], lon_cart[j,i])

    print("Before Smoothing - forcing Min/Max:", np.nanmin(forcing_level), np.nanmax(forcing_level))
    print('forcing min/max:',np.nanmin(forcing_level),np.nanmax(forcing_level))
    print('forcing abs max:',np.nanmax(np.abs(forcing_level)))
    for ii in range(0,num_smoothing_iterations): 
        forcing_level = ndimage.gaussian_filter(forcing_level,smoothing_level)
        vortadv_term_level = ndimage.gaussian_filter(vortadv_term_level,smoothing_level)
        tempadv_term_level = ndimage.gaussian_filter(tempadv_term_level,smoothing_level)
        sutcliffe_trenberth_term_level = ndimage.gaussian_filter(sutcliffe_trenberth_term_level,smoothing_level)
        Qvec_term_level = ndimage.gaussian_filter(Qvec_term_level,smoothing_level)
        sigma_level = ndimage.gaussian_filter(sigma_level,smoothing_level)
        Qx_level = ndimage.gaussian_filter(Qx_level,smoothing_level)
        Qy_level = ndimage.gaussian_filter(Qy_level,smoothing_level)

    print("After Smoothing - forcing Min/Max:", np.nanmin(forcing_level), np.nanmax(forcing_level))
    print('forcing min/max:',np.nanmin(forcing_level),np.nanmax(forcing_level))
    print('forcing abs max:',np.nanmax(np.abs(forcing_level)))

    #np.save("forcing_cart_smooth.npy", forcing_level)
    #exit()

    tmp = np.abs(forcing_level[np.isfinite(forcing_level)])

    print('n > eps:',np.sum(tmp > 2.2204e-16))
    
    aa = Qvec_term_level - forcing_level


if ( (plot_option == 18) or (plot_option == 19) ):
    omeg_e = (2*np.pi) / (24*3600)
    f0 = 2.*omeg_e*np.sin(np.deg2rad(45.))
    nlat_tup = np.shape(np.array(lats))
    nlon_tup = np.shape(np.array(lons))
    phPa = dataset['pressure_level']
    p = phPa*100.
    parr = np.array(p).astype('f')
    nz_tup = np.shape(parr)
    nz = int(nz_tup[0])
    nlat = int(nlat_tup[0])
    nlon = int(nlon_tup[0])
    print(nz,nlat,nlon)

    p3d = np.zeros((nz,nlat,nlon))

    for kk in range(0,nz):
        p3d[kk,:,:] = parr[kk]

    dp = -1*np.gradient(parr)

    uin = np.array(dataset['u']).squeeze()
    vin = np.array(dataset['v']).squeeze()
    tin = np.array(dataset['t']).squeeze()

    nz = uin.shape[0]

    u_cart_3d = []
    v_cart_3d = []
    T_cart_3d = []

    for kk in range(nz):

        utmp = wm.apply_cartesian_regridder(uin[kk,:,:],regridder)
        vtmp = wm.apply_cartesian_regridder(vin[kk,:,:],regridder)
        ttmp = wm.apply_cartesian_regridder(tin[kk,:,:],regridder)

        u_cart_3d.append(utmp)
        v_cart_3d.append(vtmp)
        T_cart_3d.append(ttmp)

    u_cart_3d = np.array(u_cart_3d)
    v_cart_3d = np.array(v_cart_3d)
    T_cart_3d = np.array(T_cart_3d)


    forcing, vort_adv_term, diff_temp_adv_term, sigma, temp_adv, vort_adv = wm.compute_qg_HeightTendency_cartesian(u_cart_3d, v_cart_3d, T_cart_3d, lat_cart, parr, f0, dx, dy, R=287.0)

    zindex = np.where(phPa == pressure_level_options[0])

    forcing_level = forcing[zindex,:,:].squeeze()
    vortadv_term_level = vort_adv_term[zindex,:,:].squeeze()
    diff_tempadv_term_level = diff_temp_adv_term[zindex,:,:].squeeze()
    sigma_level = sigma[zindex,:,:].squeeze()
    tempadv_level = temp_adv[zindex,:,:].squeeze()
    vortadv_level = vort_adv[zindex,:,:].squeeze()

    print("Before Smoothing - forcing Min/Max:", np.nanmin(forcing_level), np.nanmax(forcing_level))
    print('forcing min/max:',np.nanmin(forcing_level),np.nanmax(forcing_level))
    print('forcing abs max:',np.nanmax(np.abs(forcing_level)))
    for ii in range(0,num_smoothing_iterations): 
        forcing_level = ndimage.gaussian_filter(forcing_level,smoothing_level)
        vortadv_term_level = ndimage.gaussian_filter(vortadv_term_level,smoothing_level)
        diff_tempadv_term_level = ndimage.gaussian_filter(diff_tempadv_term_level,smoothing_level)
        sigma_level = ndimage.gaussian_filter(sigma_level,smoothing_level)
        tempadv_level = ndimage.gaussian_filter(tempadv_level,smoothing_level)
        vortadv_level = ndimage.gaussian_filter(vortadv_level,smoothing_level)

    print("After Smoothing - forcing Min/Max:", np.nanmin(forcing_level), np.nanmax(forcing_level))
    print('forcing min/max:',np.nanmin(forcing_level),np.nanmax(forcing_level))
    print('forcing abs max:',np.nanmax(np.abs(forcing_level)))

    tempadv_level *= 3600.
    

absv_mainlevel = np.array(absv_mainlevel)
slp = np.array(slp_in)
for ii in range(0,num_smoothing_iterations): 
    absv_mainlevel = ndimage.gaussian_filter(absv_mainlevel,smoothing_level)


if ( (plot_option == 13) or (plot_option == 14) ):
    results = wm.compute_deformation_cartesian(u_wind, v_wind, dx, dy)
    stretching_deformation = np.array(results['A'])*10**5
    shearing_deformation = np.array(results['B'])*10**5
    total_deformation = np.array(results['D'])*10**5
    for ii in range(0,num_smoothing_iterations): 
        stretching_deformation = ndimage.gaussian_filter(stretching_deformation,smoothing_level)
        shearing_deformation = ndimage.gaussian_filter(shearing_deformation,smoothing_level)
        total_deformation = ndimage.gaussian_filter(total_deformation,smoothing_level)


# Convert wind to knots
u_wind = u_wind*1.94384
v_wind = v_wind*1.94384

####################################################
# Get the title ready
####################################################
print(analysis_time)
dt = datetime.datetime.strptime(analysis_time, '%Y%m%d%H')
analysis_time_title = 'Analysis time: %s at %s UTC' % (dt.strftime('%d %b %Y'), dt.strftime('%H00'))

valid_time = um.advance_time(analysis_time,int(forecast_hour))

dtt = datetime.datetime.strptime(valid_time, '%Y%m%d%H')
valid_time_title = 'Valid time: %s at %s UTC' % (dtt.strftime('%d %b %Y'), dtt.strftime('%H00'))  


if ( (plot_region == 'ARCTIC') or (plot_region == 'NHEM') ):
    xarg_plot = lon_cart
    yarg_plot = lat_cart
    xarg_plot_cnt = X_cart
    yarg_plot_cnt = Y_cart
else:
    xarg_plot = X_cart
    yarg_plot = Y_cart
    xarg_plot_cnt = X_cart
    yarg_plot_cnt = Y_cart
    

golden = (np.sqrt(5)+1.)/2.
####################################################
# Figure 1
####################################################
#proj = ccrs.NorthPolarStereo(central_longitude=-90)
if ( (plot_region == 'ARCTIC') or (plot_region == 'NHEM') ):
    proj = ccrs.NorthPolarStereo(
        central_longitude=proj_latlon[1]
    )
    transform = ccrs.PlateCarree()
    transform_cnt = proj
else:
    proj = ccrs.LambertConformal(
        central_longitude=proj_latlon[1],
        central_latitude=proj_latlon[0]
    ) 
    transform = proj 
    transform_cnt = proj


fig = plt.figure(figsize=(14., 14./golden), dpi=128)  
ax = fig.add_axes([0.1, 0.1, 0.8, 0.8],projection=proj)
if ( (plot_region == 'ARCTIC') and (plot_circular == True) ):
    import matplotlib.path as mpath
    theta = np.linspace(
        0,
        2*np.pi,
        100
    )
    center = [0.5,0.5]
    radius = 0.5
    verts = np.vstack(
        [
            np.sin(theta),
            np.cos(theta)
        ]
    ).T
    circle = mpath.Path(
        verts*radius + center
    )
    ax.set_boundary(
        circle,
        transform=ax.transAxes
    )

ax.add_feature(cfeature.LAND, facecolor='beige', edgecolor='black')
#ax.add_feature(cfeature.OCEAN, facecolor='skyblue')
ax.add_feature(cfeature.COASTLINE,linewidth=1)
ax.add_feature(cfeature.STATES, linewidth=1)
gl = ax.gridlines(draw_labels=True, linewidth=2, color='gray', alpha=0.5, linestyle='-')

# Contour plots
if ( (plot_option == 1) or (plot_option == 2) ):
    cntrs1 = np.arange(5040,6000,60)
    cntrs2 = np.arange(0,2000,60)    

    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, heights_mainlevel,levels=cntrs1,
                     colors='black', transform=transform_cnt)
    ax.clabel(contour, cntrs1, inline=False, inline_spacing=0.01,fontsize=contour_fontsize)
    

if plot_option == 2:
    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, heights_lowerlevel,levels=cntrs2,
                     colors='black', linestyles='dashed', transform=transform_cnt)
    ax.clabel(contour, cntrs2, colors='black', inline=False, inline_spacing=0.01,fontsize=contour_fontsize)

if plot_option == 3:
    cntrs1 = np.arange(4020,5400,30)
    cntrs2 = np.arange(5430,5800,30)    

    cntrs3 = np.arange(5040,6000,60)


    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, thickness,levels=cntrs1,
                     colors='blue', linestyles='dashed',transform=transform_cnt)
    ax.clabel(contour, colors='black',inline=False, inline_spacing = 0.001, fontsize=contour_fontsize)
    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, thickness, levels=[5400],
                     colors='blue', linestyles='solid',transform=transform_cnt)
    ax.clabel(contour, [5400], inline=False, inline_spacing = 0.01, fontsize=contour_fontsize)
    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, thickness, levels=cntrs2,
                     colors='red', linestyles='dashed',transform=transform_cnt)
    ax.clabel(contour, cntrs2, colors='black', inline=False, inline_spacing=0.01,fontsize=contour_fontsize) 
    


if plot_option == 4:
    overlay_windbarbs = False
    cntrs1 = np.arange(892,1060,4)
    cntrs2 = np.arange(5040,6000,60)
    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, slp, levels=cntrs1,
                     colors='black', linestyles='solid', transform=transform_cnt)
    ax.clabel(contour, cntrs1, colors='black', inline=False, inline_spacing=0.01,fontsize=contour_fontsize)
    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, heights_mainlevel, levels=cntrs2,
                     colors='blue', linestyles='solid', transform=transform_cnt)
    ax.clabel(contour, cntrs2, colors='black', inline=False, inline_spacing=0.01,fontsize=contour_fontsize)

if plot_option == 5:
    overlay_windbarbs = True
    cntrs1 = np.arange(892,1060,4)
    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, slp, levels=cntrs1,
                     colors='black', linestyles='solid', transform=transform_cnt)
    ax.clabel(contour, cntrs1, colors='black', inline=False, inline_spacing=0.01,fontsize=contour_fontsize)
if plot_option == 6:
    overlay_windbarbs = True
    t2m_degC = t2m - 273.15
    cntrs1 = np.arange(-60,65,5)
    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, t2m_degC, levels=cntrs1,
                     colors='red', linestyles='solid', transform=transform_cnt)
    ax.clabel(contour, cntrs1, colors='black', fmt = '%i', inline=False, inline_spacing=0.01,fontsize=contour_fontsize)
if plot_option == 7:
    overlay_windbarbs = True
    temps850_degC = temps_mainlevel - 273.15
    cntrs1 = np.arange(-80,85,2)
    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, temps850_degC, levels=cntrs1,
                     colors='red', linestyles='solid', transform=transform_cnt)
    ax.clabel(contour, cntrs1, colors='black', fmt = '%i', inline=False, inline_spacing=0.01,fontsize=contour_fontsize)
if plot_option == 8:
    overlay_windbarbs = True

    mstats(heights_mainlevel)

    cntrs1 = np.arange(2450,3011,50)
    cntrs2 = np.arange(0,2000,60)    

    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, heights_mainlevel, levels=cntrs1, colors='black', transform=transform_cnt)
    ax.clabel(contour, cntrs1, inline=False, inline_spacing=0.01,fontsize=contour_fontsize)
if plot_option == 9:
    overlay_windbarbs = True

    cmin = 5
    cmax = 50  
    cint = 5
    cntrs1 = np.arange(cmin,cmax+cint,cint)

    if ( (plot_region == 'ARCTIC') or (plot_region == 'NHEM') ):
        cf = ax.pcolormesh(
            xarg_plot,
            yarg_plot,
            absv_mainlevel,
            vmin=cmin,
            vmax=cmax,
            shading='auto',
            cmap='gist_heat_r',
            transform=transform
    )
    elif plot_region == 'TEST':
        cmax = np.nanpercentile(np.abs(temps700_degC),99)

        cf = ax.pcolormesh(
            xarg_plot,
            yarg_plot,
            absv_mainlevel,
            vmin=-cmax,
            vmax=cmax,
            shading='auto',
            cmap='gist_heat_r',
            transform=transform
        )
    else:
        cf = ax.contourf(xarg_plot, yarg_plot, absv_mainlevel, levels=cntrs1, cmap="gist_heat_r",extend='both',transform=transform)

    #cf = ax.contourf(xarg_plot_cnt, yarg_plot_cnt, absv_mainlevel, levels=np.arange(5, 50, 5), cmap="gist_heat_r", transform=transform_cnt)
    # Add colorbar
    cbar = plt.colorbar(cf, orientation="horizontal", pad=0.05)
    cbar.set_label("500 mb Vorticity (1/s)")
if plot_option == 10:
    overlay_windbarbs = True

    cmin = 5
    cmax = 50  
    cint = 5
    cntrs1 = np.arange(cmin,cmax+cint,cint)

    if ( (plot_region == 'ARCTIC') or (plot_region == 'NHEM') ):
        cf = ax.pcolormesh(
            xarg_plot,
            yarg_plot,
            absv_mainlevel,
            vmin=cmin,
            vmax=cmax,
            shading='auto',
            cmap='gist_heat_r',
            transform=transform
    )
    elif plot_region == 'TEST':
        cmax = np.nanpercentile(np.abs(temps700_degC),99)

        cf = ax.pcolormesh(
            xarg_plot,
            yarg_plot,
            absv_mainlevel,
            vmin=-cmax,
            vmax=cmax,
            shading='auto',
            cmap='gist_heat_r',
            transform=transform
        )
    else:
        cf = ax.contourf(xarg_plot, yarg_plot, absv_mainlevel, levels=cntrs1, cmap="gist_heat_r",extend='both',transform=transform)

    #cf = ax.contourf(xarg_plot_cnt, yarg_plot_cnt, absv_mainlevel, levels=np.arange(5, 50, 5), cmap="gist_heat_r", transform=transform_cnt)
    # Add colorbar
    cbar = plt.colorbar(cf, orientation="horizontal", pad=0.05)
    cbar.set_label("700 mb Vorticity (1/s)")

    cntrs1 = np.arange(4020,5400,30)
    cntrs2 = np.arange(5430,5800,30)    

    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, thickness, levels=cntrs1,
                     colors='blue', linestyles='dashed',transform=transform_cnt)
    ax.clabel(contour, colors='black',inline=False, inline_spacing = 0.001, fontsize=contour_fontsize)
    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, thickness, levels=[5400],
                     colors='blue', linestyles='solid',transform=transform_cnt)
    ax.clabel(contour, [5400], inline=False, inline_spacing = 0.01, fontsize=contour_fontsize)
    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, thickness, levels=cntrs2,
                     colors='red', linestyles='dashed',transform=transform_cnt)
    ax.clabel(contour, cntrs2, colors='black', inline=False, inline_spacing=0.01,fontsize=contour_fontsize) 
if plot_option == 11:
    overlay_windbarbs = True
    temps700_degC = temps_mainlevel - 273.15

    cmin = -40
    cmax = 20
    cint = 2
    cntrs1 = np.arange(cmin,cmax+cint,cint)

    if ( (plot_region == 'ARCTIC') or (plot_region == 'NHEM') ):
        cf = ax.pcolormesh(
            xarg_plot,
            yarg_plot,
            temps700_degC,
            vmin=cmin,
            vmax=cmax,
            shading='auto',
            cmap='RdBu_r',
            transform=transform
    )
    elif plot_region == 'TEST':
        cmax = np.nanpercentile(np.abs(temps700_degC),99)

        cf = ax.pcolormesh(
            xarg_plot,
            yarg_plot,
            temps700_degC,
            vmin=-cmax,
            vmax=cmax,
            shading='auto',
            cmap='RdBu_r',
            transform=transform
        )
    else:
        cf = ax.contourf(xarg_plot, yarg_plot, temps700_degC, levels=cntrs1, cmap="RdBu_r",extend='both',transform=transform)
    
    #cf = ax.contourf(xarg_plot_cnt, yarg_plot_cnt, temps700_degC, levels=cntrs1, cmap="RdBu_r", transform=transform)
    # Add colorbar
    cbar = plt.colorbar(cf, orientation="horizontal", pad=0.05)
    cbar.set_label(r"700 hPa temperature ($^{\circ}$C)")
if plot_option == 12:
    overlay_windbarbs = True

    cmin = 2700
    cmax = 3300 
    cint = 30
    cntrs1 = np.arange(cmin,cmax+cint,cint)

    if ( (plot_region == 'ARCTIC') or (plot_region == 'NHEM') ):
        cf = ax.pcolormesh(
            xarg_plot,
            yarg_plot,
            heights_mainlevel,
            vmin=cmin,
            vmax=cmax,
            shading='auto',
            cmap='RdBu_r',
            transform=transform
    )
    elif plot_region == 'TEST':
        cmax = np.nanpercentile(np.abs(heights_mainlevel),99)

        cf = ax.pcolormesh(
            xarg_plot,
            yarg_plot,
            heights_mainlevel,
            vmin=-cmax,
            vmax=cmax,
            shading='auto',
            cmap='RdBu_r',
            transform=transform
        )
    else:
        cf = ax.contourf(xarg_plot, yarg_plot, heights_mainlevel, levels=cntrs1, cmap="RdBu_r",extend='both',transform=transform)

    #cf = ax.contourf(xarg_plot_cnt, yarg_plot_cnt, heights_mainlevel, levels=cntrs1, cmap="RdBu_r", transform=transform_cnt)
    # Add colorbar
    cbar = plt.colorbar(cf, orientation="horizontal", pad=0.05)
    cbar.set_label("700 mb heights (m)")

    cntrs2 = np.arange(-60,40,2)   
    temps700_degC = temps_mainlevel - 273.15 

    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, temps700_degC, levels=cntrs2,
                     colors='red', linestyles='dashed',transform=transform_cnt)
    ax.clabel(contour, colors='black',inline=False, inline_spacing = 0.001, fontsize=contour_fontsize)
if plot_option == 13:
    overlay_windbarbs = True   

    cmin = 2
    cmax = 23
    cint = 2
    cntrs1 = np.arange(cmin,cmax+(cint/2),cint)

    if ( (plot_region == 'ARCTIC') or (plot_region == 'NHEM') ):
        cf = ax.pcolormesh(
            xarg_plot,
            yarg_plot,
            total_deformation,
            vmin=cmin,
            vmax=cmax,
            shading='auto',
            cmap='magma_r',
            transform=transform
    )
    elif plot_region == 'TEST':
        cmax = np.nanpercentile(np.abs(total_deformation),99)

        cf = ax.pcolormesh(
            xarg_plot,
            yarg_plot,
            total_deformation,
            vmin=-cmax,
            vmax=cmax,
            shading='auto',
            cmap='magma_r',
            transform=transform
        )
    else:
        cf = ax.contourf(xarg_plot, yarg_plot, total_deformation, levels=cntrs1, cmap="magma_r",extend='both',transform=transform)

    #cf = ax.contourf(xarg_plot_cnt, yarg_plot_cnt, total_deformation, levels=cntrs1, cmap="viridis", transform=transform)
    # Add colorbar
    cbar = plt.colorbar(cf, orientation="horizontal", pad=0.05)
    cbar.set_label("Deformation (1/s)")
   
    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, stretching_deformation, levels=cntrs1,
                     colors='blue', linestyles='dashed',transform=transform_cnt)
    ax.clabel(contour, colors='black',inline=False, inline_spacing = 0.001, fontsize=contour_fontsize)

    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, shearing_deformation, levels=cntrs1,
                     colors='red', linestyles='solid',transform=transform_cnt)
    ax.clabel(contour, colors='black',inline=False, inline_spacing = 0.001, fontsize=contour_fontsize)
if plot_option == 14:
    overlay_windbarbs = True   
    cmin = 0.2
    cmax = 1.8
    cint = 0.1
    #um.filter_numeric_nans(fronto_unit,cmax,cmax,'high')

    mstats(fronto_unit)

    cntrs1 = np.arange(cmin,cmax+cint,cint)
    cntrs2 = np.arange(1,5.3,0.4)
    cntrs3 = np.arange(-60,60,2)

    if ( (plot_region == 'ARCTIC') or (plot_region == 'NHEM') ):
        cf = ax.pcolormesh(
            xarg_plot,
            yarg_plot,
            fronto_unit,
            vmin=cmin,
            vmax=cmax,
            shading='auto',
            cmap='gist_heat_r',
            transform=transform
    )
    elif plot_region == 'TEST':
        cmax = np.nanpercentile(np.abs(forcing_level),99)

        cf = ax.pcolormesh(
            xarg_plot,
            yarg_plot,
            fronto_unit,
            vmin=-cmax,
            vmax=cmax,
            shading='auto',
            cmap='gist_heat_r',
            transform=transform
        )
    else:
        cf = ax.contourf(xarg_plot, yarg_plot, fronto_unit, levels=cntrs1, cmap="gist_heat_r",extend='both',transform=transform)

    #cf = ax.contourf(xarg_plot_cnt, yarg_plot_cnt, fronto_unit, levels=cntrs1, cmap="hot_r", transform=transform)
    # Add colorbar
    cbar = plt.colorbar(cf, orientation="horizontal", pad=0.05)
    cbar.set_label("K / (100 km * 3 h)")

    temps_degC = temps_mainlevel - 273.15

    mstats(stretching_deformation)

    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, temps_degC, levels=cntrs3, colors='red',linestyles='dashed',transform=transform_cnt)
    ax.clabel(contour, colors='black',inline=False, inline_spacing = 0.001, fontsize=contour_fontsize)
   
    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, stretching_deformation, levels=cntrs2,
                     colors='blue', linestyles='dashed',transform=transform_cnt)
    ax.clabel(contour, colors='black',inline=False, inline_spacing = 0.001, fontsize=contour_fontsize)

    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, shearing_deformation, levels=cntrs2,
                     colors='green', linestyles='solid',transform=transform_cnt)
    ax.clabel(contour, colors='black',inline=False, inline_spacing = 0.001, fontsize=contour_fontsize)

if plot_option == 15:
    overlay_windbarbs = True
    scaling_factor = 10**17
    forcing_level = forcing_level*scaling_factor
    vortadv_term_level = vortadv_term_level*scaling_factor
    tempadv_term_level = tempadv_term_level*scaling_factor

    cmin = -5
    cmax = 5
    cint = 0.2

    cntrs1 = np.arange(cmin,cmax+cint,cint)
    cint2 = 3*cint
    cntrs2 = np.arange(cmin,cmax+cint2,cint2)

    # automatic colormap scaling based on the maximum absolute value of the forcing level
    #cmax = np.nanmax(np.abs(forcing_level))
    #cntrs1 = np.linspace(-cmax,cmax,21)

    print("X_cart shape:", X_cart.shape)
    print("Y_cart shape:", Y_cart.shape)
    print("forcing_level shape:", forcing_level.shape)

    print("X_cart min/max:",np.nanmin(X_cart),np.nanmax(X_cart))
    print("Y_cart min/max:",np.nanmin(Y_cart),np.nanmax(Y_cart))
    print("lon_cart min/max:",np.nanmin(lon_cart),np.nanmax(lon_cart))
    print("lat_cart min/max:",np.nanmin(lat_cart),np.nanmax(lat_cart))

    print("Qvec_term_level:", np.nanmin(Qvec_term_level), np.nanmax(Qvec_term_level)),np.nanmax(np.abs(Qvec_term_level))
    print("forcing_level:", np.nanmin(forcing_level), np.nanmax(forcing_level),np.nanmax(np.abs(forcing_level)))

    print(np.nanmax(np.abs(np.diff(xarg_plot,axis=1))))

    if ( (plot_region == 'ARCTIC') or (plot_region == 'NHEM') ):
        cf = ax.pcolormesh(
            xarg_plot,
            yarg_plot,
            forcing_level,
            vmin=cmin,
            vmax=cmax,
            shading='auto',
            cmap='RdBu_r',
            transform=transform
    )
    elif plot_region == 'TEST':
        cmax = np.nanpercentile(np.abs(forcing_level),99)

        cf = ax.pcolormesh(
            xarg_plot,
            yarg_plot,
            forcing_level,
            vmin=-cmax,
            vmax=cmax,
            shading='auto',
            cmap='RdBu_r',
            transform=transform
        )
    else:
        cf = ax.contourf(xarg_plot, yarg_plot, forcing_level, levels=cntrs1, cmap="RdBu_r",extend='both',transform=transform)

    
    cbar = plt.colorbar(cf, orientation="horizontal", pad=0.05)
    cbar.set_label("x 10^-17 Pa-1 s-3")
   
    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, tempadv_term_level, levels=cntrs2[np.where(cntrs2>0)],
                     colors='blue', linestyles='dashed',extend='both',transform=transform_cnt)
    ax.clabel(contour, colors='black',inline=False, inline_spacing = 0.001, fontsize=contour_fontsize)

    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, vortadv_term_level, levels=cntrs2[np.where(cntrs2>0)],
                     colors='red', linestyles='solid',transform=transform_cnt)
    ax.clabel(contour, colors='black',inline=False, inline_spacing = 0.001, fontsize=contour_fontsize)

if plot_option == 16:
    overlay_windbarbs = True
    scaling_factor = 10**17
    
    sutcliffe_trenberth_term_level = sutcliffe_trenberth_term_level*scaling_factor

    cmin = -2.5
    cmax = 2.5
    cint = 0.1
  

    cntrs1 = np.arange(cmin,cmax+cint,cint)
    cint2 = 3*cint
    cntrs2 = np.arange(cmin,cmax+cint2,cint2)

    if ( (plot_region == 'ARCTIC') or (plot_region == 'NHEM') ):
        cf = ax.pcolormesh(
            xarg_plot,
            yarg_plot,
            sutcliffe_trenberth_term_level,
            vmin=cmin,
            vmax=cmax,
            shading='auto',
            cmap='RdBu_r',
            transform=transform
     )
    elif plot_region == 'TEST':
        cmax = np.nanpercentile(np.abs(forcing_level),99)

        cf = ax.pcolormesh(
            xarg_plot,
            yarg_plot,
            sutcliffe_trenberth_term_level,
            vmin=-cmax,
            vmax=cmax,
            shading='auto',
            cmap='RdBu_r',
            transform=transform
        )
    else:
        cf = ax.contourf(xarg_plot, yarg_plot, sutcliffe_trenberth_term_level, levels=cntrs1, cmap="RdBu_r",extend='both',transform=transform)

    #cf = ax.contourf(xarg_plot, yarg_plot, sutcliffe_trenberth_term_level, levels=cntrs1, cmap="RdBu_r", transform=transform)
    # Add colorbar
    cbar = plt.colorbar(cf, orientation="horizontal", pad=0.05)
    #cbar.set_label("x 10^12 Pa s-1 m-1")
    cbar.set_label("x 10^-17 Pa-1 s-3")
   
if plot_option == 17:
    overlay_windbarbs = False
    scaling_factor = 10**17
    
    Qvec_term_level = Qvec_term_level*scaling_factor

    cmin = -2
    cmax = 2.5
    cint = 0.1
    Qvec_term_level = um.filter_numeric_nans(Qvec_term_level,cmax,cmax,'high')
    Qvec_term_level = um.filter_numeric_nans(Qvec_term_level,cmin,cmin,'low')

    qx_ceil = np.nanmean(Qx_level) + (2.*np.nanstd(Qx_level))
    qx_floor = np.nanmean(Qx_level) - (2.*np.nanstd(Qx_level))
    Qx_level = um.filter_numeric_nans(Qx_level,qx_ceil,qx_ceil,'high')
    Qx_level = um.filter_numeric_nans(Qx_level,qx_floor,qx_floor,'low')
    
    qy_ceil = np.nanmean(Qy_level) + (2.*np.nanstd(Qy_level))
    qy_floor = np.nanmean(Qy_level) - (2.*np.nanstd(Qy_level))   
    Qy_level = um.filter_numeric_nans(Qy_level,qy_ceil,qy_ceil,'high')
    Qy_level = um.filter_numeric_nans(Qy_level,qy_floor,qy_floor,'low')
  

    cntrs1 = np.arange(cmin,cmax+cint,cint)
    cint2 = 3*cint
    cntrs2 = np.arange(cmin,cmax+cint2,cint2)

    if ( (plot_region == 'ARCTIC') or (plot_region == 'NHEM') ):
        cf = ax.pcolormesh(
            xarg_plot,
            yarg_plot,
            Qvec_term_level,
            vmin=cmin,
            vmax=cmax,
            shading='auto',
            cmap='RdBu_r',
            transform=transform
    )
    elif plot_region == 'TEST':
        cmax = np.nanpercentile(np.abs(forcing_level),99)

        cf = ax.pcolormesh(
            xarg_plot,
            yarg_plot,
            Qvec_term_level,
            vmin=-cmax,
            vmax=cmax,
            shading='auto',
            cmap='RdBu_r',
            transform=transform
        )
    else:
        cf = ax.contourf(xarg_plot, yarg_plot, Qvec_term_level, levels=cntrs1, cmap="RdBu_r",extend='both',transform=transform)

    #cf = ax.contourf(xarg_plot, yarg_plot, Qvec_term_level, levels=cntrs1, cmap="RdBu_r", transform=transform)
    # Add colorbar
    cbar = plt.colorbar(cf, orientation="horizontal", pad=0.05)
    #cbar.set_label("x 10^12 Pa s-1 m-1")
    cbar.set_label("x 10^-12 Pa-1 s-3")

    skip = 6
    cff = ax.quiver(xarg_plot[::skip, ::skip], yarg_plot[::skip, ::skip],
           Qx_level[::skip, ::skip], Qy_level[::skip, ::skip],
           color='black', transform=transform,scale=2e-11)
if plot_option == 18:
    overlay_windbarbs = True
    scaling_factor = 10**14
    forcing_level = forcing_level*scaling_factor
    vortadv_term_level = vortadv_term_level*scaling_factor
    diff_tempadv_term_level = diff_tempadv_term_level*scaling_factor

    cmin = -16
    cmax = 16
    cint = 1
  
  
    cntrs1 = np.arange(cmin,cmax+cint,cint)
    cint2 = 3*cint
    cntrs2 = np.arange(cmin,cmax+cint2,cint2)

    if ( (plot_region == 'ARCTIC') or (plot_region == 'NHEM') ):
        cf = ax.pcolormesh(
            xarg_plot,
            yarg_plot,
            forcing_level,
            vmin=cmin,
            vmax=cmax,
            shading='auto',
            cmap='RdBu_r',
            transform=transform
    )
    elif plot_region == 'TEST':
        cmax = np.nanpercentile(np.abs(forcing_level),99)

        cf = ax.pcolormesh(
            xarg_plot,
            yarg_plot,
            forcing_level,
            vmin=-cmax,
            vmax=cmax,
            shading='auto',
            cmap='RdBu_r',
            transform=transform
        )
    else:
        cf = ax.contourf(xarg_plot, yarg_plot, forcing_level, levels=cntrs1, cmap="RdBu_r",extend='both',transform=transform)

    #cf = ax.contourf(xarg_plot, yarg_plot, forcing_level, levels=cntrs1, cmap="RdBu_r", transform=transform)
    # Add colorbar
    cbar = plt.colorbar(cf, orientation="horizontal", pad=0.05)
    cbar.set_label("x 10^14 s-3")
   
    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, diff_tempadv_term_level, levels=cntrs2[np.where(cntrs2>0)],
                     colors='blue', linestyles='dashed',transform=transform_cnt)
    ax.clabel(contour, colors='black',inline=False, inline_spacing = 0.001, fontsize=contour_fontsize)

    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, vortadv_term_level, levels=cntrs2[np.where(cntrs2>0)],
                     colors='red', linestyles='solid',transform=transform_cnt)
    ax.clabel(contour, colors='black',inline=False, inline_spacing = 0.001, fontsize=contour_fontsize)

if plot_option == 19:
    overlay_windbarbs = True

    cmin = -4
    cmax = 4
    cint = 0.1
    cntrs1 = np.arange(-cmin,cmax,cint)

    if ( (plot_region == 'ARCTIC') or (plot_region == 'NHEM') ):
        cf = ax.pcolormesh(
            xarg_plot,
            yarg_plot,
            tempadv_level,
            vmin=cmin,
            vmax=cmax,
            shading='auto',
            cmap='RdBu_r',
            transform=transform
    )
    elif plot_region == 'TEST':
        cmax = np.nanpercentile(np.abs(forcing_level),99)

        cf = ax.pcolormesh(
            xarg_plot,
            yarg_plot,
            tempadv_level,
            vmin=-cmax,
            vmax=cmax,
            shading='auto',
            cmap='RdBu_r',
            transform=transform
        )
    else:
        cf = ax.contourf(xarg_plot, yarg_plot, tempadv_level, levels=cntrs1, cmap="RdBu_r",extend='both',transform=transform)

    #cf = ax.contourf(xarg_plot, yarg_plot, tempadv_level, levels=cntrs1, cmap="RdBu_r", transform=transform)
    # Add colorbar
    cbar = plt.colorbar(cf, orientation="horizontal", pad=0.05)
    cbar.set_label("700-hPa temperature advection (K/hr)")

    cntrs2 = np.arange(-60,40,2)   
    temps700_degC = temps_mainlevel - 273.15 

    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, temps700_degC, levels=cntrs2,
                     colors='red', linestyles='dashed',transform=transform_cnt)
    ax.clabel(contour, colors='black',inline=False, inline_spacing = 0.001, fontsize=contour_fontsize)
if plot_option == 20:
    overlay_windbarbs = True

    cmin = 1
    cmax = 3.6
    cint = 0.05 
    cntrs1 = np.arange(cmin,cmax,cint)

    sigma_level = sigma_level*10**6

    if ( (plot_region == 'ARCTIC') or (plot_region == 'NHEM') ):
        cf = ax.pcolormesh(
            xarg_plot,
            yarg_plot,
            sigma_level,
            vmin=cmin,
            vmax=cmax,
            shading='auto',
            cmap='RdBu_r',
            transform=transform
    )
    elif plot_region == 'TEST':
        cmax = np.nanpercentile(np.abs(forcing_level),99)

        cf = ax.pcolormesh(
            xarg_plot,
            yarg_plot,
            sigma_level,
            vmin=-cmax,
            vmax=cmax,
            shading='auto',
            cmap='RdBu_r',
            transform=transform
        )
    else:
        cf = ax.contourf(xarg_plot, yarg_plot, sigma_level, levels=cntrs1, cmap="RdBu_r",extend='both',transform=transform)

    #cf = ax.contourf(xarg_plot, yarg_plot, sigma_level, levels=cntrs1, cmap="RdBu_r", transform=transform)
    # Add colorbar
    cbar = plt.colorbar(cf, orientation="horizontal", pad=0.05)
    cbar.set_label("700-hPa Sigma (*10^6 K kg-2 m^4 s^2)")

    cntrs2 = np.arange(-60,40,2)   
    temps700_degC = temps_mainlevel - 273.15 

    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, temps700_degC, levels=cntrs2,
                     colors='red', linestyles='dashed',transform=transform_cnt)
    contour = ax.contour(xarg_plot_cnt, yarg_plot_cnt, temps700_degC, levels=cntrs2,
                     colors='red', linestyles='dashed',transform=transform_cnt)
    ax.clabel(contour, colors='black',inline=False, inline_spacing = 0.001, fontsize=contour_fontsize)

gl = ax.gridlines(draw_labels=True, linewidth=2, color='gray', alpha=0.3, linestyle='-',xlocs=np.arange(-180,181,45), ylocs=np.arange(0,90,10))
if plot_region == 'CONUS':
    ax.set_extent(
        [-125,-65,25,50],
        crs=ccrs.PlateCarree()
    )
elif plot_region == 'NAMERICA':
    ax.set_extent(
        [-145,-35,25,70],
        crs=ccrs.PlateCarree()
    )
elif plot_region == 'NHEM':
    ax.set_extent(
        [-180,180,30,90],
        crs=ccrs.PlateCarree()
    )
    overlay_windbarbs = False
elif plot_region == 'ARCTIC':
    ax.set_extent(
        [-180,180,50,90],
        crs=ccrs.PlateCarree()
    )
    overlay_windbarbs = False
um.bold_labels(ax,label_fontsize)

if overlay_windbarbs == True:
# Add wind barbs
    u_wind = np.array(u_wind)
    v_wind = np.array(v_wind)
    for ii in range(num_smoothing_iterations):
        u_wind = ndimage.gaussian_filter(u_wind,3.75)
        v_wind = ndimage.gaussian_filter(v_wind,3.75)
# Subsample data for better visualization (e.g., every 5th grid point)
    ax.barbs(
        xarg_plot[::barb_interval,::barb_interval],
        yarg_plot[::barb_interval,::barb_interval],
        u_wind[::barb_interval,::barb_interval],
        v_wind[::barb_interval,::barb_interval],
        length=6,
        transform=transform
    )

# Add title and labels
if plot_option == 1:
    ax.set_title(f"500-hPa Geopotential Heights (GFS) (60 m interval)\n {analysis_time_title}\n  {valid_time_title} (Forecast hour {forecast_hour})", fontsize=14)
if plot_option == 2:
    ax.set_title(f"500-hPa Geopotential Heights (solid) (60 m interval)\n 1000-hPa Geopotential Heights (dashed) (60 m interval)\n {analysis_time_title}\n  {valid_time_title} (Forecast hour {forecast_hour})", fontsize=14)
if plot_option == 3:
    ax.set_title(f"1000:500 mb Thickness (GFS) (30 m interval)\n {analysis_time_title}\n  {valid_time_title} (Forecast hour {forecast_hour})", fontsize=14)
    #ax.set_title(f"1000:500 hPa Thickness (GFS) (dashed; 60 m interval)\n 500-hPa heights (solid black; 60 m interval; labels in green)\n {analysis_time_title}\n  {valid_time_title} (Forecast hour {forecast_hour})", fontsize=14)
if plot_option == 4:
    ax.set_title(f"Mean sea level pressure (GFS) (black) (4 hPa interval)\n {analysis_time_title}\n  {valid_time_title} (Forecast hour {forecast_hour})", fontsize=14)
if plot_option == 5:
    ax.set_title(f"Mean sea level pressure (GFS) (black) (4 hPa interval)\n {analysis_time_title}\n  {valid_time_title} (Forecast hour {forecast_hour})", fontsize=14)
if plot_option == 6:
    ax.set_title(f"2-m temperature (GFS) (red) (5 degC interval)\n {analysis_time_title}\n  {valid_time_title} (Forecast hour {forecast_hour})", fontsize=14)
if plot_option == 7:
    ax.set_title(f"{str(plot_pressure_levels[0])}-hPa temperature (GFS) (contours) (2 degC interval)\n {analysis_time_title}\n  {valid_time_title} (Forecast hour {forecast_hour})", fontsize=14)
if plot_option == 8:
    ax.set_title(f"850-hPa Geopotential Heights (solid) (50 m interval) and wind barbs\n {analysis_time_title}\n  {valid_time_title} (Forecast hour {forecast_hour})", fontsize=14)
if plot_option == 9:
    ax.set_title(f"{str(plot_pressure_levels[0])}-hPa Vorticity (GFS) (*10-5 s-1) and Wind (knots)\n {analysis_time_title}\n  {valid_time_title} (Forecast hour {forecast_hour})", fontsize=14)
if plot_option == 10:
    ax.set_title(f"700-hPa Vorticity (GFS) (*10-5 s-1), Wind (knots), and 1000:500 hPa thickness (30 m interval)\n {analysis_time_title}\n  {valid_time_title} (Forecast hour {forecast_hour})", fontsize=14)
if plot_option == 11:
    ax.set_title(f"{str(plot_pressure_levels[0])}-hPa temperature (GFS) (5 degC interval) and Wind (knots)\n {analysis_time_title}\n  {valid_time_title} (Forecast hour {forecast_hour})", fontsize=14)
if plot_option == 12:
    ax.set_title(f"700-hPa temperature (GFS) (2 degC interval), Heights (30 m interval), and Wind (knots)\n {analysis_time_title}\n  {valid_time_title} (Forecast hour {forecast_hour})", fontsize=14)
if plot_option == 13:
    ax.set_title(f"{str(plot_pressure_levels[0])}-hPa Total Deformation (color fill), Stretching Deformation (Dashed blue), and Shearing Deformation (Solid red) (s-1)\n {analysis_time_title}\n  {valid_time_title} (Forecast hour {forecast_hour})", fontsize=14)
if plot_option == 14:
    ax.set_title(f"{str(plot_pressure_levels[0])}-hPa Frontogenesis (color fill) (K / (100 km * 3 h)), Temp. (Dashed red) (degC), Stretching Deformation (Dashed blue), and Shearing Deformation (Solid red)\n {analysis_time_title}\n  {valid_time_title} (Forecast hour {forecast_hour})", fontsize=14)
if plot_option == 15:
    ax.set_title(f"{str(plot_pressure_levels[0])}-hPa QG Ascent from total forcings (color fill) (*10^-17 Pa s-3), temperature adv. (Dashed blue), and diff. vorticity adv. (Solid red)\n {analysis_time_title}\n  {valid_time_title} (Forecast hour {forecast_hour})", fontsize=14)
if plot_option == 16:
    ax.set_title(f"{str(plot_pressure_levels[0])}-hPa QG Ascent from Sutcliffe-Trenberth Thermal Wind Advection Term (color fill) (*10^17 Pa s-3)\n {analysis_time_title}\n  {valid_time_title} (Forecast hour {forecast_hour})", fontsize=14)
if plot_option == 17:
    ax.set_title(f"{str(plot_pressure_levels[0])}-hPa QG Ascent from Q-vector Form (color fill) (*10^-17 Pa s-3)\n {analysis_time_title}\n  {valid_time_title} (Forecast hour {forecast_hour})", fontsize=14)
if plot_option == 18:
    ax.set_title(f"{str(plot_pressure_levels[0])}-hPa QG-$\chi$ RHS (color fill; reds = $\chi<0$) (*10^-14 s-3), diff. TADV (Dashed blue = $\chi < 0$), and $\zeta_a$ adv. (Solid red = $\chi < 0$)\n {analysis_time_title}\n  {valid_time_title} (Forecast hour {forecast_hour})", fontsize=14)
if plot_option == 19:
    ax.set_title(f"{str(plot_pressure_levels[0])}-hPa temperature advection (color fill) (K hr-1), temperature (Dashed red) (degC), and wind (barbs)\n {analysis_time_title}\n  {valid_time_title} (Forecast hour {forecast_hour})", fontsize=14)
if plot_option == 20:
    ax.set_title(f"{str(plot_pressure_levels[0])}-hPa Sigma (*10^6 K kg-2 m^4 s^2)\n {analysis_time_title}\n  {valid_time_title} (Forecast hour {forecast_hour})", fontsize=14)

#ax.set_xlabel("X distance (m)")
#ax.set_ylabel("Y distance (m)")

save_name = imagedir + figname + ".png"
plt.savefig(save_name, bbox_inches='tight')   


plt.show()
