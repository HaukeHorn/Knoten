# Verteiltes Schreiben allein haelt keinen lokalisierten Knoten

Stand: 2026-12-11. Analytischer Referenzvergleich, keine Freigabe
einer neuen Grunddynamik und keine Simulation.

Der [Zwei-Adressen-Vergleich](fifo_oriented_local_addresses_2026-12-11.md)
scheitert nicht mehr an der Auslese, sondern an der lokalen
Erneuerung. Hier wird diese Erneuerung in der einfachsten
skalaren Weise vorausgesetzt: Eine Dichte schreibt gleichzeitig
ueberall ihre eigene Historie. Trotzdem schliesst positive
lineare Diffusion im offenen Raum lokalisierte stationaere
Traeger aus. Fuer monoton verblassende Altersgewichte sind
auch wiederkehrende Dichtebewegungen ausgeschlossen,
einschliesslich Wiederkehr bis auf Translation oder Rotation.

## Das verteilte Vergleichsmodell

Sei $\rho(t,x)\ge0$ eine Dichte fester endlicher Masse $M>0$.
Die Altersdichte ist $u(t,a)=\rho(t-a)$, mit
$\partial_t u+\partial_a u=0$ und $u(t,0)=\rho(t)$.
Definiere $m(t)=\int_0^H w(a)u(t,a)\,da$ und
$W=\int_0^H w(a)\,da$. Das aktuelle Profil folgt

$$
\partial_t\rho=D\Delta\rho-g\nabla\cdot(\rho\nabla(K*m))
              =\nabla\cdot(\rho\nabla\mu),\qquad
\mu=D\log\rho-gK*m,\qquad D,g>0.
$$

$K$ ist ein radialer, beschraenkter, positiv definiter Gausskernel;
das Minuszeichen im Driftpotential steht fuer Anziehung.
Das Modell ersetzt den Einzelschreiber durch eine verteilte
Schreibdichte. Eine solche nichtlineare Schliessung ist nicht
die Gleichung fuer den Erwartungswert des nativen FIFO.
Betrachtet werden regulaere positive Loesungen mit endlicher
Entropie und hinreichendem Abfall fuer partielle Integration,
oder periodische raeumliche Randbedingungen auf einem Torus.

## Die Dissipation zaehlt auch den auslaufenden Eintrag

Schreibe $\|f\|_K^2=\int f(K*f)\,dx\ge0$ und
$d_a=\rho-u(t,a)$. Fuer nichtnegative, nicht wachsende Gewichte
$w$ mit integrierbarer erster Ableitung auf $[0,H]$ setze

$$
\mathcal F=
D\int\rho\log\rho\,dx
-\frac{gW}{2}\|\rho\|_K^2
+\frac g2\int_0^H w(a)\|d_a\|_K^2\,da.
$$

Die Ableitung nach der aktuellen Dichte bei festgehaltener
Historie ist $\mu$ bis auf eine Konstante. Im Zeitfluss
gilt $\partial_t d_a=\partial_t\rho-\partial_a d_a$.
Partielle Integration in Ort und Alter sowie $d_0=0$ geben

$$
\frac{d\mathcal F}{dt}
=-\int \rho|\nabla\mu|^2\,dx
 -\frac g2 w(H)\|d_H\|_K^2
 +\frac g2\int_0^H w'(a)\|d_a\|_K^2\,da
\le0.
$$

Der mittlere Term ist der Verlust an der endlichen
FIFO-Kante. Damit erfasst die Rechnung ein rechteckiges
Altersfenster ebenso wie einen abgeschnittenen exponentiellen
Verlauf. Beim unendlichen integrablen monotonen Fenster
verschwindet er, weil $w(H)\to0$ und $\|d_H\|_K^2$ beschraenkt
bleibt. Das Funktional ist ein Lyapunov-Test, keine Behauptung
ueber erhaltene physikalische Energie.

Da $\mathcal F$ gegen gemeinsame raeumliche Verschiebungen und
(bei radialem Kernel) Drehungen invariant ist, muss bei einer
Wiederkehr der **gesamten** Historie bis auf dieselbe Isometrie
das Integral der Dissipation null sein. Aus $\rho>0$ folgt
$\nabla\mu=0$ und damit $\partial_t\rho=0$. Dies schliesst
eine wandernde oder rotierende lokale Struktur ebenso aus
wie eine zeitperiodische Formschwankung.

## Stationaritaet und die Grenze des Auswegs

Bei einer stationaeren Historie gilt $m=W\rho$. Ein regulaerer
stationaerer Zustand mit verschwindendem Randterm hat durch
Testen der Gleichung mit $\mu$ ebenfalls $\nabla\mu=0$.
Er muesste daher

$$
\rho(x)=C\exp\!\left[\frac{gW}{D}(K*\rho)(x)\right]
$$

erfuellen. Wegen $\|K*\rho\|_\infty\le M\|K\|_\infty$ ist dies
auf $\mathbb R^d$ fuer $C>0$ nicht integrierbar. Dieses letzte
Argument braucht nur einen beschraenkten stationaeren
Kraftpotentialterm; die Form oder das Vorzeichen von $w$ aendert
es nicht, solange $W$ endlich bleibt. Auf einem Torus mit
Volumen $V$ und nichtnegativem $K$ gilt unter den obigen Annahmen
stattdessen $\sup\rho\le (M/V)\exp(gWM\|K\|_\infty/D)$.
Bei festem $M$ und periodisierten Gausskernen mit gleichmaessig
beschraenkter Norm kann kein lokaler Dichteanteil festen
Volumens diesen Grenzuebergang als Traeger ueberstehen.
Das sagt nichts ueber einen Grenzwert bei fester mittlerer Dichte.

Die stationaere Grenze passt zur gedachtnislosen
[Aggregations-Diffusions-Literatur](https://arxiv.org/abs/1803.01915).
Die Rechnung hier betrifft zusaetzlich die Altersdissipation
und benutzt nicht die gedachtnislose Gleichung als Schliessung
der Verzoegerung. [Kaib](https://arxiv.org/abs/1604.07298) zeigt den
Gegenfall fuer entartete nichtlineare Diffusion: Bei passenden
Parametern sind kompakte stationaere Profile moeglich.
Ersetzt man hier die Entropie durch eine entsprechende konvexe
Dichteenergie, behaelt die Altersbilanz trotzdem ihr
Vorzeichen. Wo $\rho>0$ gilt, bleibt die Bewegung dissipativ;
lokalisierte Gleichgewichte liefern nicht automatisch einen
wiederkehrenden Freiheitsgrad.

**Konsequenz.** Verteiltes Schreiben ersetzt den knappen
Schreibkanal, aber eine skalare, nur relaxierende Version
erzeugt damit noch keine autonomen rotierenden Traeger.
Ein zeitlich oszillierendes Gewicht faellt aus dem Beweis der
Monotonie heraus, nicht aus der stationaeren Schranke. Weder
das Vorzeichenwechseln noch das Hinzufuegen weiterer Schreiber
ist daher allein ein positiver Test. Transporte von Richtung
oder Impuls und bereits vorhandene konservative Referenzmodelle
bleiben davon unberuehrt. Keine Aussage ueber die native
diskrete Vektorkraft, Vorlaeufermuster auf endlicher Zeit
oder eine Ableitung von Gravitation und Quantendynamik.

Der [passive Oszillatorvergleich](distributed_passive_oscillator_limit_2026-12-11.md)
trennt anschliessend schwingende, reziprok realisierte Antwort
von einem eingesetzten signierten Kernel mit oszillatorischer
Instabilitaet. Der passive Oszillator allein hebt die
Dichterelaxation nicht auf.
