# Welche Ladung kann ein ausgerichtetes Vektorgedaechtnis binden?

Stand: 2026-12-12. Analytischer Symmetrietest, keine neue Update-Regel.
Der [Fernfeldtest](oriented_charge_gap_2026-12-12.md) verlangt fuer
energetische Bindung einer Rotationsladung eine hinreichend hohe
Unterkante der **ladungstragenden** Moden. Eine gemeinsame spontane
Ausrichtung der Vektormemory liefert fuer die naheliegende Achsenladung
genau das Gegenteil, auch wenn ein Verwindungsterm die Groesse haelt.

## Die Kippungen tragen gerade die Achsenladung

Betrachte einen kontinuierlich zeitentwickelten Vergleich mit endlich
vielen reellen Vektoren $Y=(Y_1,\ldots,Y_H)$ pro Ort, raeumlich homogener
Regel und exakter gemeinsamer **interner** $SO(3)$-Symmetrie. Der stabile
homogene Zustand sei $Y_*=(m_1 e_3,\ldots,m_H e_3)$, $m\ne0$, bei
verschwindenden Impulsen. Die kinetische Metrik $M(k)$ sei regulaer
positiv am Wellenzahlursprung, ohne gyroskopischen linearen Zeitterm.
Der nichtnegative Energie-Hessian $H(k)$ sei dort stetig, wie bei
endlicher Reichweite oder summierbaren Kopplungen. Das sind Annahmen
eines Kandidaten, keine nachgewiesenen Eigenschaften des nativen FIFO.

Fuer die Drehgeneratoren $T_a Y_j=e_a\times Y_j$ sind
$v=T_1Y_*$ und $T_2Y_*$ zwei unabhaengige Nullrichtungen von $H(0)$.
Denn alle homogen gemeinsam gedrehten Zustaende sind wieder stationaer;
Ableiten dieser Aussage liefert $H(0)T_aY_*=0$. Beide Richtungen
bilden unter der verbliebenen Drehung um $e_3$ ein Paar:
$T_3v=T_2Y_*$ und $T_3^2v=-v$. Die zugehoerige Ladung lautet bei
kanonischem Impuls $\Pi$ im quadratischen Fernfeld
$Q_3=\int \Pi\cdot T_3 u\,dx$, wobei $u=Y-Y_*$. Der lineare Term
fehlt, weil $T_3Y_*=0$; daraus folgt gerade nicht, dass die Moden
neutral sind.

Das zeigt ein breites linearisiertes Paket direkt. Setze
$u=a f_R v$, $\dot u=b f_R T_3v$ und $\Pi=M\dot u$ mit einem reellen,
in $L^2$ normierten Profil $f_R(x)=R^{-3/2}f(x/R)$, wobei $f$ einen
glatten kompakten Fourier-Traeger hat. Schreibe
$h_R=\langle f_R v,H(f_R v)\rangle$ und
$m_R=\langle f_R T_3v,M(f_R T_3v)\rangle$. Dann sind
$E_2=(a^2h_R+b^2m_R)/2$ und $Q_3=abm_R$. Bei $h_R>0$ macht
$b/a=\sqrt{h_R/m_R}$ das Verhaeltnis $E_2/|Q_3|$ gleich
$\sqrt{h_R/m_R}$. Da $h_R\to0$ und $m_R$ positiv bleibt, kann es
beliebig klein werden. Bei $h_R=0$ genuegt ein beliebig kleines
nichtverschwindendes $b/a$. Kopplungen zwischen den Altern der
Memory koennen relative Kippungen versteifen, aber diese gemeinsame
Drehung bleibt weich. Das ist der hier benoetigte Spezialfall der
[Goldstone-Argumentation](https://arxiv.org/abs/1203.0609), ohne eine
Aussage ueber gyroskopische Systeme oder lokale Eichsymmetrien.

## Wie dieselben Vektorslots eine andere Ladung tragen koennten

Ein unabhaengiger interner Generator $C$, der mit $T_a$ kommutiert
und den Hintergrund unveraendert laesst, erfuellt dagegen
$C T_aY_*=T_a C Y_*=0$. Fuer **diese** Ladung sind die kollektiven
Kippungen neutral. Algebraisch kann $C$ zwei Richtungen im Raum der
Altersindizes mischen, waehrend es den Profilvektor $m$ festhaelt
(mindestens drei Altersplaetze). Dazu waere kein eigenstaendiges
externes Feld noetig, aber die vollstaendige Dynamik muesste diese
Mischung als Symmetrie besitzen. Die Geometrie allein erzwingt sie nicht.

Die unveraenderte FIFO-Schreibkante stellt genau hier eine Huerde dar.
Sei $S e_j=e_{j+1}$ fuer $j<H-1$ und $S e_{H-1}=0$ der Altersschub;
der direkte neue Write belegt $e_0$. Eine lineare interne Mischung,
die mit dem Altersschub kommutiert und den Write-Eingang bei beliebigem
angelegtem Inhalt unveraendert laesst, muss $CS=SC$ und $Ce_0=0$
erfuellen. Wegen $e_j=S^j e_0$ folgt $Ce_j=0$ fuer jedes Alter.
Die postulierte unabhaengige Drehung ist daher **keine exakte Symmetrie
dieser Schreibkante**. Das schliesst eine emergente Naeherung oder
einen anders fortgeschriebenen lokalen Zustand nicht aus.

**Konsequenz.** Drehimpuls um die spontane Memory-Achse ist in diesem
Ansatz kein geeigneter Kandidat fuer eine energetisch gebundene Ladung.
Eine andere Ladung gewinnt erst dann Erklaerungskraft, wenn die zugehoerige
Symmetrie in der Schreibregel nachweisbar ist und die geladenen Moden
eine ausreichende Luecke haben. Neutrale weiche Moden waeren dann
vertraeglich, aber noch weder Gravitation noch Quantenmechanik.
