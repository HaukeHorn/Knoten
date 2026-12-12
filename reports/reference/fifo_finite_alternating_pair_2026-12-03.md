# Alternierendes FIFO-Paar bei festem physischem Abstand

Stand: 2026-12-03. Analytischer Anschluss an den
[alternierenden Nahgrenzwert](fifo_alternating_pair_limit_2026-12-03.md).
Ein Schreiber, keine eingesetzte Paarkraft, kein Ziellauf.

**Ergebnis.** Ein einziger fester Parametersatz erzeugt fuer jede
endliche Speicherlaenge $H\ge2$ einen lokal stabilen Ortswechsel
in offenem Raum. Der Abstand liegt zwischen einer und rund
1.04 Kernelbreiten. Eine getrennte Praeparation von A verschiebt B
sowohl beim ersten Write als auch nach Relaxation. Der reine
Ortswechsel mit denselben Slots zeigt keine solche Antwort.
Das sind weiterhin keine zwei selbstaendig erneuerten Knoten.

## Ein fester Parametersatz, alle endlichen Horizonte

Verwende den attraktiven Gaussvergleich
$K(x)=-A_0\exp(-|x|^2/(2s^2))$ und
$w_j=\alpha q^j$, $q=1-\alpha=1/5$, ohne Finite-H-Normierung.
Waehle einmal $\eta w_1 A_0/s^2=e^{1/2}$ und setze das Rauschen
null. Kernel, Gain und Altersfaktor bleiben bei Variation von
$H$ gleich. Sei $W_o=\sum_{j<H,\,j\ \mathrm{ungerade}}w_j$.
Auf einer Zweipunktbahn liefern nur ungerade Alter Kraft. Der
Abstand $r_H$ muss $\eta W_o (A_0/s^2)e^{-r_H^2/(2s^2)}=1$
erfuellen. Also

$$
1\le r_H^2/s^2=1+2\log(W_o/w_1)
           \le 1-2\log(1-q^2).
$$

Die Wahl mit kleinem $q$ dient einer expliziten
Stabilitaetsschranke, nicht der Annaeherung an einen Zielwert.

## Stabilitaet ohne Eigenwertsuche

Die Hesse-Bloecke sind an beiden Orten gleich. In einer
Laengs- oder Querrichtung lautet die native Linearisierung
$u_{n+1}=u_n-\sum_{j=1}^{H-1} c_j(u_n-u_{n-j})$.
Bei geradem $j$ ist in beiden Richtungen
$c_j=e^{1/2}q^{j-1}$. Bei ungeradem $j$ gilt quer
$c_j=w_j/W_o$, laengs $c_j=(1-r_H^2/s^2)w_j/W_o$.
Die Translationswurzel ist immer $\lambda=1$.
Nach ihrer Abspaltung und mit $z=\lambda^{-1}$ sind alle
weiteren nichtnulligen Multiplikatoren durch

$$
Q(z)=1+\sum_{j=1}^{H-1}c_j(z+\cdots+z^j)=0
$$

gegeben. Laengs ist bei $|z|\le1$

$$
|Q(z)-1|\le\sum_j j|c_j|
\le
\frac{2 e^{1/2}q+[-2\log(1-q^2)](1+q^2)}
     {(1-q^2)^2}
<0.82 .
$$

Quer ist $\sum_{j\,\mathrm{ungerade}}c_j=1$. Daher faktorisiert
$Q(z)=(1+z)S(z)$, mit $S(0)=1$. Der Koeffizient von $z^k$
in $S$ fuer $k\ge1$ ist die Summe der $c_j$ mit
$j\ge k+1$ und $j\equiv k+1$ mod 2. Die Summen aller
nichtkonstanten Koeffizienten sind deshalb hoechstens

$$
\frac{e^{1/2}q+q^2}{(1-q^2)^2}<0.41 .
$$

Folglich liegen alle nichtneutralen Multiplikatoren strikt
innerhalb des Einheitskreises. Die einfachen querliegenden
Wurzeln $1$ und $-1$ entsprechen Verschiebung und Orientierung
der Verbindungsachse. Der Zweischritt fixiert die ganze Familie
der alternierenden Historien. In lokalen Koordinaten um
diese Familie kontrahiert die Normalrichtung in einer
angepassten Norm, waehrend die Aenderung entlang der Familie
von der Ordnung des Normalfehlers und damit summierbar ist.
Das gibt fuer jedes feste endliche $H$ nichtlineare lokale
Anziehung modulo Verschiebung und Drehung; vgl. die allgemeine
[Theorie normaler Hyperbolizitaet](https://doi.org/10.1007/BFb0092042).
Eine uniforme Groesse der Einzugsgebiete in $H$ wird nicht behauptet.

## Getrennte Praeparation und bleibende Antwort

Vor dem ersten Write nach B verschiebe alle in A liegenden
geraden Anfangsslots um dieselbe kleine Laengsaenderung $a$.
Die ungeraden B-Slots bleiben fest. Dieser Eingriff haelt
Besuchsreihenfolge und Altersgewichte fest. Schreibe
$\phi(r)=(A_0/s^2)e^{-r^2/(2s^2)}$. Dann ist die
Verschiebung des ersten neuen B-Punkts entlang der Achse
genau $(r_H+a)[1-\eta W_o\phi(r_H+a)]$. Ihre Ableitung bei
$a=0$ ist $r_H^2/s^2>0$. Fuer den Nullvergleich einer exakt
linearen Kraft mit $\eta W_o\phi\equiv1$ wechseln dieselben
beiden vorbereiteten Orte weiter, aber B bewegt sich nicht.

Auch nach Relaxation bleibt eine Translation. In der
Laengslinearisierung ist

$$
I_n=u_n+\sum_{j=1}^{H-1}c_j\sum_{k=1}^j u_{n-k}
$$

erhalten. Der Endpunkt beider Phasen verschiebt sich daher bei
der A-Praeparation um $\chi_H a+O(a^2)$, mit

$$
\chi_H=
\frac{1+\sum_j c_j\lfloor j/2\rfloor}{1+\sum_j j c_j}
=\frac12+\frac{r_H^2/s^2}{2(1+\sum_j j c_j)}>\frac12 .
$$

Der Nenner ist wegen der Laengsschranke positiv. Nichtlinear
weicht $I_n$ pro Schritt nur quadratisch von der Erhaltung ab:
Im kollinearen Fall kontrahieren die Abweichungen zur
verschobenen Zweipunktfamilie exponentiell, und der
gemeinsame Versatz faellt aus den Kraftdifferenzen heraus.
Die summierten Reste sind deshalb $O(a^2)$.

Damit haengt B nicht nur von der Ankunft, sondern von der
getrennt gesetzten Ortsinformation in A ab, bei erhaltenem
endlichem Paarabstand. Der Endversatz ist kein mechanischer
Rueckstoss und kein Beleg fuer Impulserhaltung: Die
ungleiche Antwort auf die beiden Praeparationsphasen zeigt
die Rolle der Update-Reihenfolge. Beide Orte muessen
weiterhin vom selben Schreiber besucht werden. Nicht
gezeigt sind Formation, Robustheit unter Rauschen,
ausgedehnte Einzelknoten oder eine ueber Writes hinausgehende
Wechselwirkung.
