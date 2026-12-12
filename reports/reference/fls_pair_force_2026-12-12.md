# Die Newton-artige Kopplung am vorbereiteten Kernpaar

Stand: 2026-12-12. Analytischer Test derselben klassischen
Friedberg--Lee--Sirlin-Referenz, keine neue Dynamik und kein Lauf.

Der [Einzelkernvergleich](fls_carrier_common_source_2026-12-11.md)
liefert die genaue Beziehung $E=vS$ zwischen Ruheenergie
und skalarer Fernquellstaerke. Der
[schwach gebundene Grenzfall](fls_schrodinger_poisson_bridge_2026-12-12.md)
fixiert $G_*=1/(4\pi v^2)$. Hier gibt der volle Feldstress am
vorbereiteten Paar denselben Koeffizienten fuer den
Impulsfluss. Es wird keine Kraft zwischen den Profilen
eingesetzt. Die langreichweitige Anziehung war qualitativ
schon bei [Levin und Rubakov](https://arxiv.org/abs/1010.0030)
bekannt; hier wird sie gegen Energie und Feldstress normiert.

## Ein Anfangszustand mit zwei getrennten Kernen

Seien $(u_i,s_i)$ zwei feste glatte radiale Einfrequenzprofile
im masselosen Modell, mit $|\omega_i|<m=\sqrt g\,v$,
Energien $E_i$ und skalarer Quellstaerke $S_i$, $i=A,B$.
Die Zentren liegen bei $\mp L e_1$ und $D=2L$.
Praepariert wird die Summe der beiden $u$-Profile samt
Geschwindigkeiten, mit beliebigen internen Phasen, und
$s=s_A+s_B-v$, $s_t=0$. Dies sind Anfangsdaten, keine
stationaere Paarloesung. Die $u_i$ fallen exponentiell;
radiale Integration von $\Delta s_i=\sigma_i=2g s_i|u_i|^2$
gibt $s_i-v=-S_i/(4\pi r_i)$ bis auf exponentielle Fehler
einschliesslich der benoetigten Ableitungen.

## Dieselbe Kopplung in Energie und Impuls

Schreibe $\delta_i=s_i-v$. In der Anfangsenergie des Paars
geben die skalaren Gradienten den Kreuzterm
$\int\nabla s_A\cdot\nabla s_B$.
Die beiden linearen Aenderungen des Kopplungspotentials
$g s^2|u|^2$ sind $\int\delta_B\sigma_A+\int\delta_A\sigma_B$.
Die Gradientenintegration liefert genau
$-\int\delta_B\sigma_A=-\int\delta_A\sigma_B$;
der Flaechenterm im Unendlichen verschwindet. Die Terme
mit $\delta_B^2|u_A|^2$ bzw. $\delta_A^2|u_B|^2$
sind $O(D^{-2})$, die direkten Ueberlappungen der
massiven Profile exponentiell klein. Innerhalb des
Radius $D/2$ um A unterscheidet sich das Coulomb-Potential
von B von seinem Wert in A um hoechstens eine Konstante
mal $|x-c_A|/D^2$. Der verbleibende $\sigma_A$-Tail
faellt exponentiell. Damit

$$
E_{\rm Paar}(0)-E_A-E_B
=\int\delta_B\sigma_A+O(D^{-2})
=-\frac{S_A S_B}{4\pi D}+O(D^{-2})
=-\frac{G_*E_AE_B}{D}+O(D^{-2}).
$$

Unabhaengig davon liefert die lokale Impulsbilanz
fuer den rechten Halbraum $P_{B,1}$ die Rate
$\dot P_{B,1}=\int_{x_1=0}T_{11}$. Ziehe den Stress
der beiden isolierten, jeweils impulsstationaeren
Profile ab. Beim masselosen Feld bleibt an der
Mittelebene fuehrend

$$
\partial_1s_A\,\partial_1s_B
 -\nabla_\perp s_A\cdot\nabla_\perp s_B
=-\frac{S_A S_B}{16\pi^2(L^2+|x_\perp|^2)^2}.
$$

Denn die axialen Gradienten sind entgegengesetzt
und die transversalen gleichgerichtet. Die Integration
ueber die Ebene ergibt $\pi/L^2$ fuer den Bruch ohne
Vorfaktor. Die massiven und die restlichen skalaren
Beitraege sind exponentiell klein. Somit

$$
\dot P_{B,1}(t)=-\frac{S_A S_B}{4\pi D^2}
                +O(e^{-\eta D})
              =-\frac{G_*E_AE_B}{D^2}+O(e^{-\eta D})
$$

fuer ein festes kurzes Zeitfenster und ein $\eta>0$.
Der Koeffizient ist unabhaengig von der relativen
internen Phase. Die Bilanz bestimmt den Impuls des
Halbraums, nicht schon eine beschleunigte Kernkoordinate.

**Kontrolle des Zeitfensters.** Bei festgehaltenen
Einzelprofilen sind die glatten lokalen Anfangsnormen
gleichmaessig in $D$ beschraenkt; die semilineare
Wellengleichung liefert damit ein gemeinsames kurzes
Zeitfenster. Im festen Anfangskegel eines
Mittelebenenpunkts ist das massive Feld
$O(e^{-\eta' r})$ mit $r=\sqrt{L^2+|x_\perp|^2}$.
Dasselbe gilt fuer die Differenz des Vermittlers von
der zeitunabhaengigen Summe seiner dort harmonischen
Coulomb-Tails: Der Anfangsfehler ist exponentiell klein,
und die Vermittlerquelle ist quadratisch im kleinen
massiven Feld. Lokale Energieabschaetzungen fuer
die Wellendifferenz geben die gleiche Ordnung fuer
die ersten Ableitungen, danach ist der Fehler
ueber die Ebene integrierbar (bei kleinerem $\eta$).
Dies setzt keine in $D$ wachsende Stabilitaetszeit
und keinen gleichzeitigen schwach gebundenen
Grenzwert voraus.

## Eine Uhr im konstant geaenderten Hintergrund

Ein zusaetzlicher, exakt abgegrenzter Phasenvergleich
folgt aus der Skalierung
$(u,s)(t,x)\mapsto\lambda(u,s)(\lambda t,\lambda x)$.
Sie aendert den Randwert zu $\lambda v$ und erhaelt
die interne Noether-Ladung. Jede isolierte Frequenz
skaliert deshalb auf diesem Ast mit $v$:
$\delta\omega/\omega=\delta v/v$ fuer eine konstante
Randwertaenderung. In einer adiabatischen lokalen
Naeherung waere die konstante Verschiebung in B
durch den fernen Kern A gleich $-S_A/(4\pi D)$;
die entsprechende relative Frequenzverschiebung
waere $-G_*E_A/D$. Die Skalierungsidentitaet ist
exakt, ihre hier genannte Uebertragung auf ein
bewegtes Paar nicht. Sie ist eine klassische
Feldphasenvorhersage, keine Zweigverschraenkung.

**Entscheidungsschaerfe.** Eine klassische Theorie
kann also dieselbe Newton-artige Normierung in
Kernenergie, Impulsfluss und einer statischen
Frequenzprobe tragen. Eine Paarpraeparation mit
bereits ueberlagerten Tails ist kein spaeter
lokaler Eingriff bei gleichem Anfangszustand in B.
Echte Kepler-artige Zweitraegerdynamik ist fuer die
reduzierte Hartree-Gleichung bekannt, etwa fuer
ungebundene Bahnen bei
[Krieger, Martel und Raphael](https://doi.org/10.1002/cpa.20292)
und fuer viele endliche elliptische Umlaeufe unter
besonderer Praeparation im
[Preprint von Wu](https://arxiv.org/abs/2607.01806).
Keiner dieser Saetze wird hier auf die volle
retardierte FLS-Gleichung uebertragen. Ihr
[Puls-Gegencheck](fls_carrier_common_source_2026-12-11.md)
bleibt negativ, und nichtklassische Korrelationen
oder die Herleitung der Felder aus FIFO bleiben offen.
