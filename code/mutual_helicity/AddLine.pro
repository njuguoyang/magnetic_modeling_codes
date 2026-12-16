pro AddLine,linex,liney,linez,linex1,liney1,linez1
; make the field line to be a closed line.

s = size(linex)
linex1 = dblarr(2*s[1]+1)
liney1 = dblarr(2*s[1]+1)
linez1 = dblarr(2*s[1]+1)

linex1[0:s[1]-1] = linex
liney1[0:s[1]-1] = liney
linez1[0:s[1]-1] = linez

linex1[s[1]:(2*s[1]-1)] = linex[s[1]-1] + (linex[0]-linex[s[1]-1])*findgen(s[1])/s[1];reverse(linex)
liney1[s[1]:(2*s[1]-1)] = liney[s[1]-1] + (liney[0]-liney[s[1]-1])*findgen(s[1])/s[1];reverse(liney)

hmax = max(linez)
step = linez[1]-linez[0]
xx = findgen(s[1])
zline = hmax*xx*(s[1]-xx)/(0.25*s[1]*s[1])

linez1[s[1]:(2*s[1]-1)] = -1.*step - zline

linex1[2*s[1]] = linex[0]
liney1[2*s[1]] = liney[0]
linez1[2*s[1]] = linez[0]

end