# Das native Gaussfeld ist kein eigenstaendiger lokaler Zustand

Stand: 2026-12-01. Anschluss an den
[lokalen Signaltest](fifo_local_signal_2026-12-01.md).
Unveraenderte skalare Regel, keine Feldgleichung eingesetzt.
Der [Write/Read-Audit](../kernels/field/write_read_reparameterization_audit_2026-07-30.md)
hat die exakte globale Umparametrisierung bereits gezeigt.
Hier geht es darum, ob sie auch einen **lokalen** Zustand liefert.

## Ein exaktes Feldstueck enthaelt die globale Quelle

Sei $\rho_n=\sum_{j<H}w_j\delta_{x_{n-j}}$ mit
$w_j=M_0(1-q)q^j$, $0<q<1$, und $\Phi_n=K*\rho_n$.
$K$ sei eine nichtverschwindende endliche radiale Gaussmischung
mit $m$ verschiedenen Breiten und beliebigen reellen Amplituden
(gleiche Breiten zuvor zusammenfassen). Das schliesst den
nativen attraktiven/repulsiven Doppelkernel ein.

Kennt man $\Phi_n$ exakt auf einem beliebigen nichtleeren
offenen Gebiet, ist die **ganze gewichtete Ortsverteilung**
$\rho_n$ mathematisch bestimmt. Fuer jede endliche Quelle
ist die Faltung reell analytisch: Auf kompakten komplexen
Argumentmengen sind die verschobenen Gaussfunktionen
einheitlich im Quellort beschraenkt. Stimmen zwei Faltungen
im Gebiet ueberein, stimmen sie daher ueberall ueberein.
Fouriertransformation ergibt
$\widehat K\,(\widehat\rho-\widehat{\widetilde\rho})=0$.
Die reell analytische, nichttriviale Gaussmischung
$\widehat K$ ist auf einer dichten Menge von null verschieden.
Durch Stetigkeit der Fouriertransformierten endlicher Masse
verschwindet die zweite Klammer ueberall. Die Eindeutigkeit
der Fouriertransformation liefert $\rho=\widetilde\rho$.
Dasselbe gilt fuer den exakten Gradienten auf einem offenen
Gebiet: Die globale additive Konstante ist null, da eine
Gaussfaltung endlicher Masse im Unendlichen verschwindet.

Das ist eine Aussage ueber *ideale* Daten, keine robuste
Rauschrekonstruktion und keine Rekonstruktion der
chronologischen Slots im Allgemeinen. Zum Vergleich:
[Sriperumbudur et al., Theorem 9](https://www.jmlr.org/papers/volume11/sriperumbudur10a/sriperumbudur10a.pdf)
nutzen vollen Fouriertraeger fuer positiv definite Kernel.
Die direkte Rechnung oben benoetigt keine Positivdefinitheit
der signierten Mischung.

## Endlich viele lokale Ableitungen schliessen den naechsten Schritt nicht

Sei $r\ge0$ fest. Ist $H\ge m(r+1)+3$ oder $H=\infty$ und
der Gain $\eta\ne0$, gibt es zwei volle Historien mit
demselben Kopf, denselben lokalen Rohpunkten um den Probeort,
demselben auslaufenden Punkt (bei endlichem H) und demselben
Feldwert samt allen raeumlichen Ableitungen bis Ordnung $r$
am Probeort. Trotzdem ist der bedingte **mittlere naechste**
Feldwert dort verschieden. Das gilt bei beliebiger fester
isotroper Gaussrauschstaerke, auch null.

**Konstruktion.** Probeort ist der Ursprung, der aktuelle Kopf
$a e$ mit $a>0$ und $e$ einem Einheitsvektor. Waehle ein
offenes Intervall $I$ nahe $a$, ausserhalb des Probengebiets,
und variiere $N=m(r+1)+1$ alte Positionen $t_i e$, $t_i\in I$.
Sie haben feste positive Gewichte $u_i$ und sind weder
der Kopf noch der auslaufende Eintrag. Alles andere bleibt
fest und kann ebenfalls auf der Achse liegen. Schreibe
$G_l(t)=\exp(-t^2/(2\sigma_l^2))$ und
$K_e(t)=K(te)$. Es genuegt, die $m(r+1)$ Summen

$$
F_{l,k}(t)=\sum_i u_i G_l^{(k)}(-t_i),\qquad 0\le k\le r,
$$

festzuhalten. Die Querableitungen der radialen Gaussfunktionen
am Probeort liefern nur konstante Faktoren zu diesen
Laengsableitungen oder verschwinden. Dagegen soll sich
$S(t)=\sum_i u_i K_e'(a-t_i)$, der variable Anteil des
Kraftreadouts am Kopf, aendern.

Die Ableitungen der $N$ beteiligten Einpunktfunktionen sind
auf jedem offenen Intervall linear unabhaengig. Bei gleichem
$\sigma_l$ haben die Ableitungen von $G_l^{(k)}(-t)$
verschiedene Polynomgrade mal derselben Gaussfunktion.
Zwischen Breiten trennt man die langsamste Gaussabnahme
zuerst ab und wiederholt das Argument. Fuer $K_e'(a-t)$
hat die abgeleitete breite Komponente zusaetzlich den Faktor
$\exp(at/\sigma_{\max}^2)$, nachdem die breiteste zentrierte
Gaussfunktion herausgeteilt wurde. Bei $t\to+\infty$ kann
kein zentriertes Polynom das kompensieren; schmalere
Komponenten bleiben untergeordnet. Reelle Analytizitaet
uebertraegt die Unabhaengigkeit auf $I$. Somit spannen die
Vektoren der $N$ Ableitungswerte bei $t\in I$ den ganzen
$\mathbb R^N$ auf. Waehle $N$ Punkte mit unabhaengigen
Vektoren. Die Jacobi-Matrix von $(F,S)$ hat diese Spalten
mal $u_i>0$ und ist invertierbar. Der lokale Umkehrsatz
liefert bei festem $F$ ein offenes Intervall moeglicher $S$.

**Naechster Feldwert.** Die native Write-Identitaet lautet

$$
\Phi_{n+1}(z)=q\Phi_n(z)-q w_{H-1}K(z-x_{n-H+1})
               +w_0 K(z-x_{n+1});
$$

bei $H=\infty$ entfaellt der mittlere Term. Am Probeort
sind die ersten vorhandenen Terme in beiden Armen gleich.
Der letzte hat Erwartung $w_0(K*p_\varepsilon)(-\mu e)$,
wobei $p_\varepsilon$ das Innovationsgesetz und $\mu e$
der durch $S$ variierte Mittelwert des naechsten Kopfs ist.
Die Glattung durch $p_\varepsilon$ addiert $\varepsilon^2$
zu jeder quadrierten Gaussbreite und multipliziert jede
Amplitude mit einem positiven Faktor. Die Mischung bleibt
nichttrivial, analytisch und nichtkonstant auf der Achse.
Sie ist folglich nicht konstant auf dem offenen
Mittelwertintervall. Daraus folgen zwei passende Arme
mit verschiedenem naechstem Erwartungswert. Fuer einen
Gradienten-Readout mit $r\ge 1$ kann man analog die Laengsableitung
der geglaetteten Mischung nehmen.

## Welche Route offen bleibt

Ein ideal aufgeloestes offenes Feldstueck ist bereits ein
globaler Readout. Sein Ersatz durch endlich viele aktuelle
Ableitungen am Messort ist dagegen kein exakter lokaler
Ein-Schritt-Zustand, auch wenn Kopfposition und lokale
FIFO-Rohspur mitgelesen werden. Die [festen Kontrollen](../../tests/test_fifo_field_local_closure.py)
zeigen den zweiten Befund an zwei expliziten Fenstern bis
Ableitungsordnung zwei, mit und ohne Gaussrauschen.

Der Ausschluss gilt fuer die definierte Feldobservable und
uniform ueber zulaessige Anfangsgeschichten. Er schliesst
keinen beschraenkten invarianten Unterraum, eine kontrollierte
Approximation auf einer laengeren Skala oder einen aus anderen
Variablen hergeleiteten Zustand aus. Eine exakte lokale
Felddynamik folgt aber weder aus der Faltung noch aus ihrer
Darstellung als Diffusion in einer
[Hilfskoordinate](../kernels/field/field_equation_bridge_2026-07-18.md).
Ein naechster Ansatz muss eine solche alternative Observable
und ein Fehler- oder Falsifikationskriterium vorlegen.
Ein zusaetzliches dynamisches Feld waere eine Richtungsentscheidung.

## Was bei endlicher Messgenauigkeit in B ankommt

Nachtrag 2026-12-03. Auch ein vollstaendiges, aber ungenaues Feldprotokoll
im Empfaengergebiet hebt die Ein-Schreiber-Grenze nicht auf. Es gibt
zwei messbare Beitraege: den Besuch des Kopfes und die Auslaeufer
entfernter Eintraege. Ohne Besuch gibt es weder lokale Neubildung noch
eine autonome Formdynamik der dort gespeicherten Punkte.

Sei $B^{(r)}=\{y:\operatorname{dist}(y,B)<r\}$ ein Puffer um das feste
Messgebiet $B$, mit $r>0$. Bezeichne $s$ die groesste Kernelbreite und
$C_K=M_0\sum_\ell |a_\ell|$ fuer Gaussamplituden $a_\ell$. Die Spurmasse
ist hoechstens $M_0$. Liegen die neuen Writes ausserhalb des Puffers,
ist sein lokaler Zustand genau der gealterte Teil der alten Spur:

$$
\mathbf1_{B^{(r)}}\rho_n
=q^n\sum_{0\le j<H-n} w_j\mathbf1_{B^{(r)}}(x_{-j})\delta_{x_{-j}} .
$$

Die Summe ist bei $n\ge H$ leer; fuer $H=\infty$ bleibt die Form
unveraendert und nur das Gewicht sinkt. Einzelne Ortsmaxima koennen
bei endlichem $H$ durch das vorab feststehende Ausscheiden alter
Punkte ihre Reihenfolge wechseln. Das ist keine neue lokale Mode.

Vergleiche zwei Arme, deren anfangs im Puffer liegende Punkte **samt
Alter** uebereinstimmen. Bis zum ersten Pufferbesuch in einem der Arme
hebt sich der lokale Anteil im Feldvergleich exakt auf. Jede noch
verbleibende Quelle liegt von jedem Messpunkt mindestens $r$ entfernt.
Mit $\Phi_n^\pm=(K*\rho_n^\pm)|_B$ folgt pfadweise

$$
\sup_{n\le N}\|\Phi_n^+-\Phi_n^-\|_{\infty,B}
\le 2 C_K\exp[-r^2/(2s^2)]
$$

auf dem Ereignis ohne Pufferbesuch bis $N$. Das gilt fuer das ganze
raeumliche und zeitliche Protokoll, nicht nur fuer einzelne Messpunkte.
Feste endlich viele Feldableitungen haben dieselbe Eigenschaft mit
einer Konstanten pro Ordnung und zum Beispiel $4s^2$ statt $2s^2$
im Nenner des Exponenten: Die Ableitungspolynome werden von der
Haelfte des Gaussabfalls dominiert.

Sei jetzt $D$ der kleinste Anfangsabstand der beiden Koepfe zu $B$,
$T=N\alpha$, $\varepsilon=\sigma\sqrt\alpha$ und die Drift pro Schritt
hoechstens $V\alpha$. Fuer $D>r+VT$ ist die Wahrscheinlichkeit
eines Pufferbesuchs in mindestens einem Arm unter gemeinsamen
Innovationen hoechstens

$$
p_r=\min\!\left\{1,2d\exp\!\left[-\frac{(D-r-VT)^2}{2d\sigma^2T}\right]\right\}.
$$

Denn eine Ankunft in irgendeinem Arm erfordert denselben maximalen
Rauschausschlag, siehe [Signaltest](fifo_local_signal_2026-12-01.md).
Bei $\sigma=0$ ist $p_r=0$. Daher hat jede Auswertung $f$ des Protokolls
mit $|f|\le1$ und Lipschitz-Konstante $L_f$ in der Supremumsnorm
hoechstens die Antwort

$$
\big|\mathbb E f(\Phi^+)-\mathbb E f(\Phi^-)\big|
\le 2 L_f C_K\exp[-r^2/(2s^2)]+2p_r .
$$

Das ist eine Aussage ohne Auswahl auf Nichtankunft. Mit
$r=(D-VT)/2$ bleiben bei endlicher Feldbreite, festem Zeitfenster und
gleichmaessig stabiler Auswertung beide Terme klein, wenn der Abstand
waechst. Die Schranken sind uniform in $H$. Sie verbieten keine
subtilere Messung mit wachsender Genauigkeit oder eine spaetere
Ankunft. Sie gelten auch fuer eine fuer beide Arme vorgegebene
Kernel-Zeitfolge, sofern Breite und Amplituden uniform beschraenkt
sind. Ein vom entfernten Zustand abhaengiger Kernel waere dagegen
ein zusaetzlicher Zugriff, nicht dieselbe Auswertung.

**Konsequenz.** Das exakte offene Feldstueck kann sehr wohl die globale
Quelle bestimmen; es tut dies nicht robust bezueglich Abstand. Schon
zwei rauschfreie, konstante und getrennt platzierte Vollhistorien
haben disjunkte Quellen mit unveraenderter positiver Masse, waehrend
ihre B-Protokolle exponentiell nahe beisammenliegen, wenn beide weit
vom Messgebiet entfernt sind. Fuer diese Arme kann eine feste
absolute Messungenauigkeit irgendwann beide Protokolle erklaeren.
Die allgemeine Konditionierung analytischer Fortsetzung untersucht
[Trefethen](https://doi.org/10.1007/s10543-020-00802-7);
die Schranke hier folgt direkt aus dem FIFO und dem Gaussprofil.
Eine Fernantwort oberhalb beider Terme waere ein Unterscheidungstest
fuer eine andere Dynamik, kein Effekt dieses Feldreadouts.
