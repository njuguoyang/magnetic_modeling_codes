pro GaussLinkingNumber,linex1,liney1,linez1,linex2,liney2,linez2,Num

; calculate the gauss linking number between two lines: line1 and line2

s1 = size(linex1)
s2 = size(linex2)


linex10 = dblarr(s1[1])
liney10 = dblarr(s1[1])
linez10 = dblarr(s1[1])

linex20 = dblarr(s2[1])
liney20 = dblarr(s2[1])
linez20 = dblarr(s2[1])

tangx1 = dblarr(s1[1])
tangy1 = dblarr(s1[1])
tangz1 = dblarr(s1[1])

tangx2 = dblarr(s2[1])
tangy2 = dblarr(s2[1])
tangz2 = dblarr(s2[1])

linex10 = (linex1 + shift(linex1,1))*0.5
liney10 = (liney1 + shift(liney1,1))*0.5
linez10 = (linez1 + shift(linez1,1))*0.5

linex20 = (linex2 + shift(linex2,1))*0.5
liney20 = (liney2 + shift(liney2,1))*0.5
linez20 = (linez2 + shift(linez2,1))*0.5

tangx1 = shift(linex1,1) - linex1
tangy1 = shift(liney1,1) - liney1
tangz1 = shift(linez1,1) - linez1

tangx2 = shift(linex2,1) - linex2
tangy2 = shift(liney2,1) - liney2
tangz2 = shift(linez2,1) - linez2

sum0 = 0.d0

for i=0,s1[1]-1 do begin
    for j=0,s2[1]-1 do begin
        rx = linex10[i]-linex20[j]
        ry = liney10[i]-liney20[j]
        rz = linez10[i]-linez20[j]
        denominator = sqrt(rx^2 + ry^2 + rz^2)^3
        density = rx*(tangy2[j]*tangz1[i] - tangz2[j]*tangy1[i]) + ry*(tangz2[j]*tangx1[i] - tangx2[j]*tangz1[i]) + rz*(tangx2[j]*tangy1[i] - tangy2[j]*tangx1[i])
        sum0 = sum0 + density/denominator
    endfor
endfor

Num = sum0/(4.*!dpi)
Num = round(Num)
end