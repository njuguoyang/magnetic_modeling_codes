pro Above,lineax,lineay,lineaz,linecx,linecy,linecz,flag
; if line a above line b, then flag eq 1; if line b above line a, then flag eq -1; if these two lines are not interact, then flag eq 0.

sa = size(lineax)
sc = size(linecx)

yap = lineay[0]
yan = lineay[sa[1]-1]
ycp = linecy[0]
ycn = linecy[sc[1]-1]

xap = lineax[0]
xan = lineax[sa[1]-1]
xcp = linecx[0]
xcn = linecx[sc[1]-1]

k1 = (yap - yan)/(xap - xan)
b1 = xan*(1. - k1)

k2 = (ycp - ycn)/(xcp - xcn)
b2 = xcn*(1. - k2)

xinter = (b2 - b1)/(k1 - k2)

if (xinter gt max(lineax) or xinter gt max(linecx) or xinter lt min(lineax) or xinter lt min(linecx)) then begin
    flag = 0
endif else begin
    yinter = interpol(lineay,lineax,xinter)
    za = interpol(lineaz,lineax,xinter)
    zc = interpol(linecz,linecx,xinter)
    if (za gt zc) then begin
        flag = 1
    endif else begin
        flag = -1
    endelse
endelse
end
