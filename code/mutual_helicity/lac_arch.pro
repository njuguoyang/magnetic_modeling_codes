pro lac_arch,linex1,liney1,linez1,linex2,liney2,linez2,lac_value
; calculate the mutual helicity with the relative footpoint position by Demoulin et al. (2006).
; this computation is based on the thory proposed by Demoulin et al. (2006) SoPh.
sa = size(linex1)
sc = size(linex2)

apx = linex1[0]
apy = liney1[0]
anx = linex1[sa[1]-1]
any = liney1[sa[1]-1]

cpx = linex2[0]
cpy = liney2[0]
cnx = linex2[sc[1]-1]
cny = liney2[sc[1]-1]

acp = complex(apx,apy)
acn = complex(anx,any)

ccp = complex(cpx,cpy)
ccn = complex(cnx,cny)

;cm = (acp - ccn)*(acn - ccp)/((acp - ccp)*(acn - ccn))

alpha_cp = Imaginary(alog((acp - ccp))) - Imaginary(alog((acn - ccp)))
alpha_cn = Imaginary(alog((acn - ccn))) - Imaginary(alog((acp - ccn)))

alpha_ap = Imaginary(alog((ccp - acp))) - Imaginary(alog((ccn - acp)))
alpha_an = Imaginary(alog((ccn - acn))) - Imaginary(alog((ccp - acn)))

Above,linex1,liney1,linez1,linex2,liney2,linez2,flag

case flag of
0: lac_value = alpha_ap + alpha_an
1: lac_value = alpha_ap + alpha_an
-1: lac_value = alpha_cp + alpha_cn
endcase

lac_value = lac_value/(2.*!dpi)
end
