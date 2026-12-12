# Zwei gekoppelte Ortskoordinaten aus einem alternierenden FIFO

Stand: 2026-12-03. Analytischer Nahbereichsvergleich innerhalb der
nativen skalaren Regel. Kein zweiter Kopf, keine eingesetzte
Paarkraft und keine Zieltrajektorie.

**Ergebnis.** Nahe einem exakten Ortswechsel beschreiben die geraden
und ungeraden Writes zwei getrennt praeparierbare, langsam bewegte
Koordinaten. Ihr Grenzgesetz hat eine reziproke Drift und einen
stabilen relativen Abstand. Ein Wechsel ohne Drift liefert diesen
Befund nicht. Beide Koordinaten bleiben aber vom Besuch desselben
Schreibers abhaengig. Bei festen Kernelbreiten schrumpft ihr Abstand
in den urspruenglichen Raumkoordinaten.

## Die native Regel in zwei Schritten

Fixiere $H=2$, $0<\alpha<1$, $w_1=\alpha(1-\alpha)$ und den
rein attraktiven Vergleichskern $K(x)=-A_0\exp(-|x|^2/(2s^2))$,
mit $A_0,s>0$. Der aktuelle Slot gibt wegen $\nabla K(0)=0$
keine Kraft. Die [bereits bekannte exakte Zweipunktbahn](fifo_local_preparation_obstruction_2026-12-01.md#echte-wechselorte-als-gegenkontrolle)
ist nicht selbst eine Familie mit freiem Abstand. Hier wird
stattdessen ihre Umgebung mit verstimmtem Abstand untersucht.

Sei $h>0$, $a>0$, $\eta w_1 A_0/s^2=1+ah$ und die native
Rauschstaerke $\varepsilon=h\sigma$. Skaliere $x_n=\sqrt h\,y_n$,
und lies nach je zwei Writes $A_m=y_{2m}$ und $B_m=y_{2m-1}$.
Die beiden Initialslots sind frei setzbar. Mit $D_m=A_m-B_m$ und

$$
F_h(d)=\frac{(1+ah)e^{-h|d|^2/(2s^2)}-1}{h}\,d
$$

lautet der unveraenderte Schritt exakt

$$
\begin{aligned}
B_{m+1}&=B_m-hF_h(D_m)+\sigma\sqrt h\,\xi_{2m+1},\\
A_{m+1}&=A_m+hF_h(A_m-B_{m+1})+\sigma\sqrt h\,\xi_{2m+2}.
\end{aligned}
$$

Der zweite Write benutzt also den gerade aktualisierten Ort.
Es ist keine zusaetzliche Kreuzkopplung eingesetzt worden. Auf
Kompakta konvergiert $F_h$ mitsamt erster Ableitung gegen
$F(d)=(a-|d|^2/(2s^2))d$.

## Abgeleitete Paarantwort

In der langsamen Zeit $t=mh$ konvergiert die Paarbewegung auf
festen Zeitintervallen zum Gesetz

$$
dA=F(A-B)\,dt+\sigma\,dW_A,\qquad
dB=-F(A-B)\,dt+\sigma\,dW_B ,
$$

mit unabhaengigen Brown'schen Prozessen aus den disjunkten
Innovationsfolgen. Fuer den Beweis kopple die Gaussinkremente
mit diesen Brown'schen Inkrementen. Bis zum Verlassen eines
Kompaktums unterscheidet sich der Zweischritt vom
Euler-Maruyama-Schritt mit Drift $F$ um
$O(h^2+h^{3/2}|\xi_{2m+1}|)$ pro Paar. Summation, Gronwall und
die lokal Lipschitz-stetige Drift geben die Konvergenz in
Wahrscheinlichkeit fuer die linear interpolierten Pfade nach
dieser Kopplung. Die Lokalisierung laesst sich entfernen:
Bei $V=1+|A|^2+|B|^2$ ist der kubische Driftbeitrag zur
Ableitung von $V$ nichtpositiv ausserhalb eines festen
relativen Radius; der gesamte Generator ist durch $C V$
beschraenkt. Stoppung und Markov-Ungleichung kontrollieren
Nichtexplosion der Grenzloesung und Austritte auf endlicher Zeit.

Fuer den Differenzvektor $D=A-B$ ist die Drift $2F(D)$.
Ohne Rauschen entwickelt sich sein Betrag nach
$\dot r=2(a-r^2/(2s^2))r$, mit stabilem Abstand
$r_*=s\sqrt{2a}$ fuer $r>0$. Schon im exakten rauschfreien
FIFO gibt es im skalierten Raum den stabilen Abstand
$r_h=s\sqrt{2\log(1+ah)/h}$: Der Einzelschritt des Betrags ist
$(1+ah)e^{-hr^2/(2s^2)}r$, mit Ableitung
$1-2\log(1+ah)$ bei $r_h$. Stabilitaet ist hier relativ zur
gemeinsamen Verschiebung und freien Orientierung.
Im Grenzgesetz ist $F=-\nabla U$ fuer
$U(d)=-a|d|^2/2+|d|^4/(8s^2)$. Bei $\sigma>0$ besitzt die
Relativkoordinate die stationaere Dichte proportional zu
$\exp(-2U/\sigma^2)$, die sich bei schwachem Rauschen an
$|D|=r_*$ konzentriert. Der gemeinsame Mittelpunkt diffundiert.

**Getrennte Praeparation und Nullvergleich.** Halte $B$ fest
und verschiebe nur den Anfangsslot $A$ radial von $r_*$ weg.
Am Gleichgewichtsabstand ist
$D_A[-F(A-B)]=(A-B)(A-B)^\top/s^2$;
die radiale Anfangsantwort von $B$ hat Steigung $2a$.
Die Ankunftsreihenfolge bleibt in beiden Armen gleich.
Ein transportgleicher Nullvergleich ist der reine Swap
$y_{n+1}=y_{n-1}$, der mit exakt linearer Kraft bereits als
Vergleich definiert war. Seine zwei Orte haben dieselbe
Write-Reihenfolge, aber keinen solchen Antwortterm. Bei
kleiner radialer Praeparation um den rauschfreien Abstand
bleiben die beiden Pfade getrennt in disjunkten Umgebungen
ihrer Ausgangsorte; das Signal ist nicht nur die Ankunft.
Es verschwindet aber nicht die Abhaengigkeit von den Besuchen:
Bei Festhalten der genauen Write-Orte und -Zeiten gibt es
keinen weiteren Kanal.

## Reichweite des Befunds

Der Zweischritt ist die gewoehnliche zeitdiskrete Aufloesung
einer [Periodenverdopplung](https://www.ma.ic.ac.uk/~dturaev/kuznetsov.pdf)
(Kuznetsov, Abschnitt 4.4). Der konkrete Befund hier ist die
getrennte kontrollierte Praeparation und der hergeleitete,
transportkontrollierte Drift zweier effektiver Ortskoordinaten
im rauschenden FIFO-Grenzwert, nicht ein neuer
Bifurkationsmechanismus. Der Vergleich braucht fast exakte
Umkehr, raeumliche Aufloesung $\sqrt h$ und kleine Innovationen.
Er liefert weder zwei getrennte Schreiber noch wandernde
ausgedehnte Einzelknoten, einen Fernkanal, Traegheit oder
Quantenstruktur. Die stationaere Relativdichte ist eine
Aussage des Grenzgesetzes, kein Nachweis uniformer nativer
Lebensdauer und keine Formation aus leerem Start.
