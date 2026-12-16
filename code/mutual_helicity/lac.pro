pro lac,alinex,aliney,alinez,clinex,cliney,clinez,lac

sa = size(alinex)
lineax = dblarr(sa[1])
lineay = dblarr(sa[1])
lineaz = dblarr(sa[1])
AddLine,alinex,aliney,alinez,linex1,liney1,linez1

lineax = reverse(linex1[sa[1]:2*sa[1]-1])
lineay = reverse(liney1[sa[1]:2*sa[1]-1])
lineaz = reverse(-1.*linez1[sa[1]:2*sa[1]-1])

sc = size(clinex)
linecx = dblarr(sc[1])
linecy = dblarr(sc[1])
linecz = dblarr(sc[1])
AddLine,clinex,cliney,clinez,linex2,liney2,linez2

linecx = reverse(linex2[sc[1]:2*sc[1]-1])
linecy = reverse(liney2[sc[1]:2*sc[1]-1])
linecz = reverse(-1.*linez2[sc[1]:2*sc[1]-1])

GaussLinkingNumber,linex1,liney1,linez1,linex2,liney2,linez2,GLN
lac_arch,lineax,lineay,lineaz,linecx,linecy,linecz,Lac_value

lac = GLN + Lac_value

end
