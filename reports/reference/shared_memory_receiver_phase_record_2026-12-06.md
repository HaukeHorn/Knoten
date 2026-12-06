# Lineare Phasenspur eines lokalen Speicherimpulses

Stand: 2026-12-06. Fortsetzung des
[kausalen Empfaengervergleichs](shared_memory_retarded_receiver_2026-12-06.md).
Kein neuer Modellterm, keine Simulation und keine FIFO-Ableitung.

**Ergebnis.** Am isolierten rotierenden B-Traeger gibt es zwei
entgegengesetzte Speicherimpulse, ausschliesslich in einer entfernten
Region A. Ihre Anfangsenergie, Ladung und ihr Gesamtimpuls sind jeweils
gleich, und B startet identisch. Dennoch haben die beiden linearen
Antworten entgegengesetzte, nichtverschwindende lokale Phasenmittel.
Im leeren Medium verschwindet das entsprechende Zeitmittel. Gezeigt
ist der Cesaro-Grenzwert der linearen Antwort, kein punktweises
Abklingen und keine Aussage fuer eine endliche Stoeramplitude auf
unbegrenzter Zeit.

## Ein abgeglichener Eingriff ausserhalb des Empfaengers

Waehle einen isolierten Traeger $\psi=(f,p)$ mit $Q'(\omega)<0$ im
[energetisch koerziven Intervall](shared_memory_rotating_carrier_stability_2026-12-06.md).
Im mitrotierenden System bezeichnen $a,b$ die Amplituden- und
Phasenvariation, je mit einer Feld- und einer Speicherkomponente:

$$
\ddot a-2\omega\dot b+L_+a=0,\qquad
\ddot b+2\omega\dot a+L_-b=0 .
$$

Bei $t=0$ aendere nur die radiale interne Speichergeschwindigkeit
um $\pm\eta(x)$, mit glattem kompaktem Traeger in A; also
$a=b=\dot b=0$, $\dot a=\pm(0,\eta)$. Entlang der Amplitude $p$
ist diese Aenderung orthogonal zur ungestoerten Geschwindigkeit
$\omega Jp$ und hat keinen Ladungsbeitrag. Bei
$\int\eta\,\partial_j p=0$ fuer $j=1,2,3$ aendert sie auch den
Gesamtimpuls nicht. Das sind exakte Anfangskontrollen fuer die
endlichen spiegelbildlichen Pulse, nicht nur lineare Naeherungen.
Vor der Laufzeit von A bis zum lokalen Detektor in B ist seine
Antwort null, wie im [Kegeltest](shared_memory_retarded_receiver_2026-12-06.md).

Gleichzeitig kann $\int \eta\,\partial_\omega p\ne0$ gewaehlt
werden. Projiziere $\partial_\omega p$ mit einem glatten Gewicht
$\chi\ge0$ in A auf die drei Funktionen $\partial_jp$ und setze
$\eta$ gleich dem mit $\chi$ multiplizierten Rest. Die Ableitungen
$\partial_jp$ sind auf jeder offenen Region ausserhalb des Zentrums
linear unabhaengig, da sie die Richtungsfunktionen auf einem
offenen Winkelbereich sind und $p'(r)<0$. Eine radiale Funktion
kann dort nur dann in ihrem Span liegen, wenn sie dort verschwindet.
Das trifft auf $\partial_\omega p$ in keiner offenen Region zu:
Die Profile und ihre Frequenzableitungen sind radial analytisch
fuer $r>0$. Aus $\partial_\omega p\equiv0$ folgte wegen
$(\Omega^2-\omega^2)p=(g+h f^2)f$, dass
$\partial_\omega f$ asymptotisch ein konstantes Vielfaches von
$f$ plus $O(f^3)$ waere, mit derselben Ordnung fuer die
Ableitungen des Rests. Beim Anwenden des radialen
Profil-Hessians $S_+$ bliebe dann nur $O(f^3)$. Die
differenzierte Profilgleichung liefert aber den nichtverschwindenden
linearen Term $-(\partial_\omega A_{\omega^2})f$. Damit ist der
gewichtete Rest nicht null und
$\int\eta\,\partial_\omega p=\int\chi\,(\text{Rest})^2>0$.
Die positive Anregung kann beliebig klein gewaehlt werden.

## Was im linearen Zeitmittel bleibt

Schreibe $\psi_\omega=\partial_\omega\psi$ und
$\phi_j=\partial_j\psi$. Die Profilgleichungen liefern
$L_+\psi_\omega=2\omega\psi$, $L_-\psi=0$ und $L_+\phi_j=0$.
Die linearisierten Erhaltungsgroessen sind die Ladungsaenderung
$C=2\omega\langle\psi,a\rangle+\langle\psi,\dot b\rangle$
und, bis auf Vorzeichen, die Impulsaenderungen
$J_j=\langle\phi_j,\dot a-2\omega b\rangle$. Die verwendeten
Startdaten haben $C=J_j=0$. Zusaetzlich gilt

$$
\Theta=\langle\psi+2\omega\psi_\omega,b\rangle
 -\langle\psi_\omega,\dot a\rangle,\qquad
\dot\Theta=C .
$$

Also bleibt $\Theta=-\int p_\omega\eta$ fuer den positiven
Puls konstant. Eine reine Phase $b=\vartheta\psi$ besitzt
$\Theta=\vartheta Q'(\omega)$. Diese globale Projektion ist
schon am Anfang ungleich null, weil A im Tail desselben
B-Profils liegt. Sie ist **kein lokales Fruehsignal**.
Phasen- und Frequenzmoden sind aus Q-Ball-Stoerungstheorie
bekannt, siehe [Smolyakov](https://arxiv.org/abs/1906.02117).

Zur Trennung von Translation setze $r_j=L_-^{-1}\phi_j$ auf
dem Orthogonalraum zu $\psi$ und
$Z_j=\langle\phi_j,a\rangle+
2\omega\langle r_j,\dot b+2\omega a\rangle$.
Dann ist $\dot Z_j=J_j$; hier bleibt $Z_j=0$. Auf reinen
Translationen wirkt $Z$ ueber die strikt positive Gram-Matrix
$\langle\phi_j,\phi_k\rangle+4\omega^2\langle r_j,\phi_k\rangle$.

Die lineare Energie
$2\mathcal E=\|\dot a\|^2+\|\dot b\|^2+
\langle a,L_+a\rangle+\langle b,L_-b\rangle$ ist erhalten.
Unter $C=0$ liefert der Anteil von $\dot b$ parallel zu
$\psi$ genau den Rang-eins-Term des positiven Festladungs-Hessians.
Somit kontrolliert die Energie die Formanteile orthogonal zu
Translation und Phase, sowie die Geschwindigkeiten. Die
festen Werte von $Z$ und $\Theta$ kontrollieren die
restlichen Anteile; die gesamte lineare Loesung bleibt
gleichmaessig in der Energienorm beschraenkt.

Beim Zeitmitteln der Bewegungsgleichungen sind deshalb
$L_+\overline a_T\to0$ und $L_-\overline b_T\to0$ im Dualraum:
Alle Randterme von Geschwindigkeiten und Feldern werden
durch $T$ geteilt. Die gemittelten Geschwindigkeiten
verschwinden. Jeder schwache Grenzwert liegt damit in den
beiden Nullraeumen. $Z=0$ eliminiert die Translation, und
$\Theta$ legt die einzige verbleibende Phase fest. Fuer
einen glatten, nichtnegativen, kompakten Kernsensor $w_B$
mit $\langle w_B\psi,\psi\rangle>0$ folgt also

$$
\lim_{T\to\infty}\frac1T\int_0^T
\frac{\langle w_B\psi,b(t)\rangle}
     {\langle w_B\psi,\psi\rangle}\,dt
=-\frac{\int p_\omega\eta}{Q'(\omega)}\ne0 .
$$

Im leeren Vergleich kann derselbe Sensor verwendet werden.
Bei derselben rotierenden Bezugsfrequenz unterhalb der
Spektralkante sind die beiden Vakuum-Operatoren strikt
positiv. Die analoge Energie- und Zeitmittelrechnung hat
keinen Nullraum und liefert null, auch wenn ein
transientes Signal ankommt. Das Phasen-Readout ist relativ
zur ungestoerten Rotation definiert, keine Messung einer
absoluten Phase.

**Grenze fuer den Paartest.** A ist hier eine Eingriffsregion
im Tail eines einzelnen B-Traegers, kein zweiter Traeger.
Bei zwei Traegern waeren die relativen Phasen wirklich
vergleichbar, aber die Eingaben, die dauerhafte Koexistenz
und die Uebertragung dieses Nachweises auf das Paar sind
gesondert zu zeigen. Aus der linearen Phasenspur folgen
weder ein Ladungsaustausch noch eine Fernkraft oder eine
Quantisierung. Die Reihenfolge ist zuerst Linearisierung,
danach grosses Zeitmittel; sie wird nicht vertauscht.
