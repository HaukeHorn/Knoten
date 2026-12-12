# Zwei lokale Drehantworten in einer einzigen gespeicherten Spur

Stand: 2026-12-11. Vorbereitete Historien und eingefrorene
Auslese, keine neue Dynamik und kein Paar-Ziellauf.

Der [orientierte Achsentest](fifo_oriented_axis_selection_2026-12-11.md)
benutzte eine fertige Historie pro Antwort. Hier sind zwei
gerichtete Anteile in **derselben** Spur gleichzeitig vorhanden.
An zwei getrennten Orten sind ihre Antworten unabhaengig
praeparierbar, bis auf kontrollierbares Uebersprechen.
Das liefert zwei Adressen fuer eine Auslese, aber noch keine
eigenstaendigen Schreiber oder gegenseitige Stabilisierung.

## Ein Schreiber, zwei lokal sichtbare Antworten

Nimm die 24-Schritt-Ablagefolge des Achsentests um $c_A$ fuer
$J_x$ und um $c_B=c_A+D e_4$ fuer $J_z$, mit $D>2$.
Die beiden Folgen beginnen und enden relativ zu ihrem Zentrum
bei $e_1$. Jeweils $N$ Wiederholungen und je ein Hin- und
Rueckschritt zwischen ihren Startpunkten ergeben **eine**
geschlossene Folge von $48N+2$ Writes. A und B koennen getrennt
in umgekehrter Richtung vorbereitet werden. Das wechselt
jeweils das Vorzeichen der lokalen Drehachse, aber nicht ihre
Ortsverteilung im Periodenmittel. Die beiden Transfer-Writes
bleiben in allen vier Praeparationen identisch.

Verwende dieselben Kernelbreiten wie zuvor und verdopple beide
Gains einmalig, da jeder lokale Anteil gegen Masse $1/2$ geht.
Seien $g_s,g_v$ diese neuen, danach festen Gains. Im
gleichgewichteten Mittel ist die Masse jedes lokalen Anteils
$m_N=24N/(48N+2)$; die Transfermasse ist $2/(48N+2)$.
Auch geometrische FIFO-Gewichte liefern diesen Vergleich im
Grenzwert $N\to\infty$, $\alpha N\to0$, $\alpha H\to\infty$.
Denn das ueber eine ganze Periode normierte geometrische
Phasenprofil hat relative Gleichgewichtsschwankungen von
hoechstens $q^{-(48N+1)}-1$ bei $q=1-\alpha$. Ein unvollstaendiger
letzter Periodenrest wiegt hoechstens $q^{H-(48N+2)}$.

Fuer die Kopfableitung am Zentrum $c_i$ liefert der eigene
Anteil genau $I+2m_N(J_i-I)$ mit dem gewaehlten Vorzeichen
von $J_i$. Der andere Anteil hat dort nur Quellabstaende
zwischen $D-1$ und $D+1$. Sein Beitrag zur Ableitung ist
in Operatornorm beschraenkt durch

$$
B(D)=m_N\left[g_s\bigl(1+(D+1)^2\bigr)+g_v(D+1)\right]
             e^{-(D-1)^2/2}.
$$

Das folgt direkt aus der Gauss-Hesse-Matrix und dem
Vektorfeld-Jacobian; die Richtungsmarke hat Norm eins.
Beim Wechsel des Vorzeichens nur in A aendert sich lokal
der Kopfblock um $4m_N J_A$ bis auf das Vorzeichen der
Differenz. In B aendert er sich dagegen um hoechstens
$2B(D)$, da dessen eigene Umlaeufe und die Transfer-Writes
unveraendert bleiben. Damit bleibt die lokale Einstellung
auch fuer grosses $D$ sichtbar, obwohl der unmittelbare Effekt
der fremden Einstellung verschwindet. Am jeweils anderen Ort
gilt dasselbe. Die Aussage verlangt keine exakte Abschirmung;
Restdrift und Uebersprechen sind nicht null.

## Stabilisierung braucht fortgesetzte lokale Writes

Sei nun $\mathcal A_i$ der antisymmetrische Teil der
eingefrorenen Kopfableitung bei $c_i$. Der skalare
Gradientenkanal traegt zu ihm nichts bei. Jeder nach $k$
Writes noch vorhandene alte Eintrag ist um $q^k$ abgewertet
und kann frueher aus dem Horizont gefallen sein. Fuer
Einheitsbreite gilt
$\sup_{r\ge0} r e^{-r^2/2}=e^{-1/2}$.
Wenn alle neuen Eintraege Abstand mindestens $L\ge1$
von $c_i$ haben, ist daher

$$
\|\mathcal A_i(n+k)\|
 \le g_v\left(e^{-1/2}q^k + L e^{-L^2/2}\right).
$$

Hier ist die Gesamtmasse des Speichers hoechstens eins.
Die Rechnung gilt fuer beliebige Folge der neuen Richtungen.
Ein unbesuchter Ort kann seine sichtbare Drehantwort also
nicht dauerhaft selbst erneuern. Der direkte Gauss-Fernkanal,
der die beiden Adressen sauber trennt, liefert in diesem
Aufbau keine mit dem Abstand gleichmaessig von null
getrennte Rueckwirkung. Eine durch Kopfbewegung vermittelte
Uebertragung braucht eine eigene Reachability- und
Erneuerungsrechnung; sie ist nicht in diesem Readout gezeigt.

**Konsequenz.** Selektives stationaeres Lesen ist nicht mehr
der erste Engpass. Gesucht ist ein Mechanismus, durch den
beide Anteile sich unter derselben Dynamik erneuern und nach
einem lokalen Eingriff eine Antwort tauschen. Das unterscheidet
sich vom Referenzpaar der
[Walking-Droplet-Experimente](https://doi.org/10.1103/PhysRevFluids.3.013604),
in dem zwei physische Schreiber ein gemeinsames angetriebenes
Medium benutzen. Unser Vergleich setzt eine alte Spur ein und
weist weder eine autonome Paarbildung noch den Quanten-Phasentest
nach. Die [Festkontrollen](../../tests/test_fifo_oriented_axis_selection.py)
benutzen die vorhandene Vektorkraft an beiden Adressen.
