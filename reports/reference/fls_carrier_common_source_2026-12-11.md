# Lokalisierter Kern und Fernfeld aus derselben Dynamik

Stand: 2026-12-11. Klassischer Referenzvergleich, keine neue Grunddynamik.

Das masselose Friedberg--Lee--Sirlin-Modell beantwortet eine offene
Architekturfrage: Ein lokalisierter rotierender Kern und ein
langreichweitiges Feld koennen in derselben 3D-Dynamik bestehen,
ohne die Luecke des Kerns zu schliessen. Fuer stationaere Kerne
ist die skalare Quellenstaerke sogar exakt proportional zur
Ruheenergie. Der Gegencheck scheitert dennoch: Ein reiner Puls
des Vermittlerfelds kann dieselbe Energie tragen, ohne dessen
Quellterm zu speisen. Der Vergleich prueft weder Quantenmechanik
noch eine Herleitung aus FIFO.

## Ein konkreter Referenzfall

Wir benutzen die Normierung von
[Levin und Rubakov](https://arxiv.org/abs/1010.0030):
Der reelle Skalar $s$ und das komplex geschriebene Paar reeller
Feldkomponenten $u$ haben in vorgegebenem flachem $3+1$-Raum die Energie

$$
E=\int_{\mathbb R^3}\left(|u_t|^2+|\nabla u|^2+
  \tfrac12 s_t^2+\tfrac12|\nabla s|^2+g s^2|u|^2\right)\,dx ,
\qquad g>0.
$$

Mit $W=\partial_t^2-\Delta$ lauten die Gleichungen
$Wu=-g s^2u$ und $Ws=-2gs|u|^2$. Vorgegeben sind zwei Felder,
die Wechselwirkung und der Randwert $s\to v>0$. Um das Vakuum
$(u,s)=(0,v)$ ist $s-v$ masselos und $u$ hat Masse $\sqrt g\,v$.
Die Gleichung fuer $u$ allein wird nach Elimination von $s$ retardiert:

$$
(W+2g|u|^2)(s-v)=-2gv|u|^2.
$$

Die retardierte Inverse dieses Operators haengt vom Verlauf von $u$
ab. Dazu kommt die homogene Fortentwicklung der unabhaengigen
Anfangsdaten von $s$. Die Geschichte des reduzierten Feldes ist
damit relevant, aber das Medium und seine eigenen Freiheitsgrade
sind kein Resultat einer Punktablage.

[Loiko, Perapechka und Shnir, Abschnitte II--IV](https://arxiv.org/abs/1805.11929)
berechnen Einfrequenzloesungen mit lokalisiertem $u$ und einem
$1/r$-Term in $s$. Hier koexistieren Kernluecke und Fernantwort;
anders als beim
[Schliessen der Luecke im bisherigen 3D-Vergleich](shared_memory_gap_closure_2026-12-07.md)
sitzen sie in verschiedenen Komponenten desselben Modells. Die
Existenzbefunde stammen aus der Literatur. Die folgenden
Identitaeten sind bedingte Rechnungen an solchen Profilen.

## Statischer Positivtest: dieselbe Normierung fuer alle Kerne

Setze $u(t,x)=e^{i\omega t}f(x)$ und $s=s(x)$. Die glatten
Profile sollen endliche Energie haben, mit lokalisiertem $f$ und
einem regulaeren Coulomb-Fernfeld von $s$. Definiere die Quellstaerke
$S=\lim_{R\to\infty}\int_{|x|=R}\partial_r s\,dA$; der
Monopolterm von $s$ ist $-S/(4\pi r)$. Schreibe

$$
T=\omega^2\int |f|^2,\quad G_u=\int|\nabla f|^2,\quad
G_s=\tfrac12\int|\nabla s|^2,\quad P=g\int s^2|f|^2 .
$$

Die Profilgleichung fuer $f$, getestet mit $\bar f$, gibt
$T=G_u+P$. Die Profile machen $E-\omega Q$ stationaer, mit
$Q=2\omega\int|f|^2$. Die Raumskalierung $f(x/L),s(x/L)$
erhaelt $v$ und liefert $G_u+G_s+3(P-T)=0$. Daher ist
$G_s=2G_u$. Schliesslich liefert Multiplikation von
$\Delta s=2gs|f|^2$ mit $s$ und partielle Integration
$vS-2G_s=2P$. Zusammengesetzt folgt

$$
E=T+G_u+G_s+P=2G_s+2P=vS.
$$

Das ist weder ein Grossladungsgrenzwert noch ein Fit. In dieser
Normierung gibt es bei festem $v$ keinen freien Faktor pro
Profil. Kugelsymmetrie wurde fuer die Identitaet nicht verwendet.

## Dynamischer Gegencheck: ein Puls gleicher Energie

Setze $u=u_t=0$ und praepiere glatte kompakte Anfangsdaten
fuer $s-v$ mit positiver Energie. Man kann etwa $s_t=0$ setzen
und die Amplitude des Profils so waehlen, dass seine Energie
mit der des Kerns uebereinstimmt. Dann bleibt $u=0$ exakt und
$W(s-v)=0$. Weder seine Gradientenenergie noch seine kinetische
Energie stehen auf der rechten Seite. Finite Ausbreitung
erhaelt kompakten Traeger fuer jede endliche Zeit; zu keiner
dieser Zeiten gibt es einen von der Pulsenergie erzeugten
Monopolterm im raeumlichen Fernfeld. Der Puls kann einen lokalen
Detektor beim Durchgang beeinflussen. Das ist die direkte Welle,
nicht eine zusaetzlich von ihrem Energiefluss erzeugte Antwort.

**Konsequenz.** Das Modell ist ein Positivvergleich fuer Kerne
mit eingebautem, raeumlich verteiltem und retardiertem Medium,
und ein Gegenbeispiel zur Deutung von $vS=E$ als universeller
Quellenkopplung. Fuer einen Gravitationsanschluss ist die
[gemeinsame Antwort auf ruhende Materie und Energiefluss](einstein_common_source_benchmark_2026-12-07.md)
vor weiteren Profil- oder Paarlaeufen entscheidend. Einen
separaten Einstein-Term hinzuzufuegen waere eine neue Annahme,
keine Folgerung aus diesem Skalarvergleich.

Der [schwach gebundene Grenzfall](fls_schrodinger_poisson_bridge_2026-12-12.md)
verbindet in derselben Referenz eine Schroedinger-artige
Feldhuelle und das Newton-artige Potential und sichert eine
radiale Kernfamilie ab. Der Quell-Gegencheck bleibt bestehen.
