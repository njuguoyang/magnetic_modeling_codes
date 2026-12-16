;+
;  NAME :
;    pfss_main
; 
;  PURPOSE :
;    Compute PFSS field from boundary data
;
;  MODIFICATION HISTORY :
;    2012.09 Guo Yang @ Nanjing University
;-

pro pfss_main

;  include common block
@pfss_data_block
nr=1
nlat=1
nlon=1
;  set parameters
rtop=2.5
rgrid=3
lmax=7

;  read from ASCII file
filename='../01lowlou/field0.dat'
openr, unit, filename, /get_lun
readf, unit, nr, nlat, nlon
Bradp = fltarr(nr,nlat,nlon)
Bthep = fltarr(nr,nlat,nlon)
Bphip = fltarr(nr,nlat,nlon)
rix   = fltarr(nr)
theta0 = fltarr(nlat)
phi0   = fltarr(nlon)
readf, unit, Bradp
readf, unit, Bthep
readf, unit, Bphip
readf, unit, rix
readf, unit, theta0
readf, unit, phi0
free_lun, unit

file='../01lowlou/LowLou2D.sav'
magtype = 9   ;Low and Lou analytical solution
gridtype = 2  ;Legendre grid (default)
pfss_mag_create2,magout,magtype,nlat,nlon,gridtype,file=file       ;magout is in the (lon,lat) coordiante system.
                             ;Note that this procedure will interpolate the boundary data into teh Legendre grid.
                             ;theta and lat will be created, and they are different from theta0, which is uniform.

pfss_get_potl_coeffs,magout,rtop=rtop

pfss_potl_field,rtop,rgrid,rindex=rix,thindex=theta,phindex=phi,lmax=lmax,/trunc   ;The derived br, bth, and bph are in the (lon,lat,rad) coordinate system
;help,br,bth,bph

;Convert the Legendre grid to the uniform grid by the trilinear interpolation
nlat1 = 3
lat0  = reverse(90 - theta0[nlat1:nlat-nlat1-1]*180/!dpi)
print,'================================'
print,'min and max colatitude (theta):'
print,min(90-lat0),max(90-lat0)
print,'================================'
dloninterp = indgen(nlon)
dlatinterp = get_interpolation_index(lat,lat0)
dradinterp = indgen(nr)
br  = interpolate(br,dloninterp,dlatinterp,dradinterp,/grid)
bth = interpolate(bth,dloninterp,dlatinterp,dradinterp,/grid)
bph = interpolate(bph,dloninterp,dlatinterp,dradinterp,/grid)

;Br=Br[*,nlat1:nlat-nlat1-1,*]
;Bth=Bth[*,nlat1:nlat-nlat1-1,*]
;Bph=Bph[*,nlat1:nlat-nlat1-1,*]

Bradp=Bradp[*,nlat1:nlat-nlat1-1,*]
Bthep=Bthep[*,nlat1:nlat-nlat1-1,*]
Bphip=Bphip[*,nlat1:nlat-nlat1-1,*]

loadct,4
window,0
temp=reform(Br(*,*,0))
contour, temp, lon, lat0, nlevels=55,xstyle=1,ystyle=1,/fill,zrange=[-430,430]
write_png,'Br.png',tvrd(true=1)
window,1
temp=reform(Bth(*,*,0))
contour, temp, lon, lat0, nlevels=55,xstyle=1,ystyle=1,/fill,zrange=[-300,300]
write_png,'Bth.png',tvrd(true=1)
window,2
temp=reform(Bph(*,*,0))
contour, temp, lon, lat0, nlevels=55,xstyle=1,ystyle=1,/fill,zrange=[-300,300]
write_png,'Bph.png',tvrd(true=1)
loadct,0

nlat2= nlat-2*nlat1
Brp  = fltarr(nr,nlat2,nlon)
Bthp = fltarr(nr,nlat2,nlon)
Bphp = fltarr(nr,nlat2,nlon)

for i=0,nr-1 do begin
  for j=0,nlat2-1 do begin
    for k=0,nlon-1 do begin
      Brp[i,j,k] =Br[k,nlat2-1-j,i]
      Bthp[i,j,k]=Bth[k,nlat2-1-j,i]
      Bphp[i,j,k]=Bph[k,nlat2-1-j,i]
    endfor
  endfor
endfor

;help,Bradp,Bthep,Bphip,brp,bthp,bphp
fuer_prepro3,Bradp,Bthep,Bphip,brp,bthp,bphp

;save in ASCII file
filename='field0.dat'
openw, unit, filename, /get_lun
printf, unit, nr, nlat2, nlon
printf, unit, Brp
printf, unit, Bthp
printf, unit, Bphp
printf, unit, rix
printf, unit, theta0[nlat1:nlat-nlat1-1]
;printf, unit, reverse(theta[nlat1:nlat-nlat1-1])
printf, unit, phi
free_lun, unit

;save in ASCII file
filename='field0Low.dat'
openw, unit, filename, /get_lun
printf, unit, nr, nlat2, nlon
printf, unit, Bradp
printf, unit, Bthep
printf, unit, Bphip
printf, unit, rix
printf, unit, theta0[nlat1:nlat-nlat1-1]
printf, unit, phi
free_lun, unit

;weight function w
nd=0
w=make_array(nr,nlat2,nlon,value=1.0)
if nd gt 0 then begin
  ;d=1.0-findgen(nd)/(nd-1)                     ; a) Lin Profil
  ;d=1.0-(findgen(nd)/(nd-1))^2                 ; b) quadratic Profil
  d=(0.5+0.5*(cos((findgen(nd)/(nd-1))*!dpi))) ; c) cos Profil
  ;d=0.5*(1-tanh(5*(findgen(nd)/(nd-1)-0.5)))   ; d) tanh Profil
  ;d=1.0-0.0*findgen(nd)/(nd-1)                 ; e) hom profil, all=1
  ;d=fltarr(nd)                                 ; f) hom profil, all=0
  dr=rotate(d,2)
  x_profil=[make_array(nr-1*nd,value=1.0),d]
  y_profil=[dr,make_array(nlat2-2*nd,value=1.0),d]
  z_profil=[dr,make_array(nlon-2*nd,value=1.0),d]

  for ix=0, nr-1 do begin
    for iy=0, nlat2-1 do begin
      for iz=0, nlon-1 do begin
        w[ix,iy,iz]=(x_profil[ix]*y_profil[iy]*z_profil[iz])*w[ix,iy,iz]
      endfor
    endfor
  endfor
endif
filename='weight0.dat'
openw, unit, filename, /get_lun
printf, unit, nr, nlat2, nlon
printf, unit, w
free_lun, unit

end
