# Der L3-Kernel als lokale Bindung: stabile Marken, kein schwacher Paareffekt

Stand: 2026-12-12. Analytischer Kandidatentest zum
[ruhenden Empfaenger](sine_gordon_rest_receiver_2026-12-12.md), kein
Modellentscheid und keine Simulation. Die Kernelparameter kommen
unveraendert aus der [L3-Praeregistrierung](../project/meta/preregistration/scalar_memory_rotating_wave_l3_stability_protocol_2026-08-22.md).

**Ergebnis:** Derselbe Kernel kann zwei getrennt praeparierte lokale
Marken in einer reversiblen Kette tragen. Diese Marken haben aber null
Ueberschussenergie, streuen keine lineare Welle und koennen unter einer
festen Energieschwelle nicht verschoben werden. Die einfachste Lesart
des archivierten Kernels liefert so keinen schwachen Paarversuch mit
beweglichem, eigenstaendig energietragendem Empfaenger.

## Der einzige gepruefte Uebergang

Verwende den L3-Kernel mit Delta-Deposition als Potential einer Bindung
zwischen Nachbarplaetzen einer eindimensionalen Kette:

$$
U(r)=e^{-r^2/2}-\frac72e^{-r^2/18}.
$$

Die Ortsfolge des einen FIFO-Kopfs wird hierbei **nicht** fortgesetzt.
Die Nachbarschaft und die Konsistenzregel zweiter Ordnung sind neue
Annahmen des Vergleichs. Der Speicherort $j\in\mathbb Z$ traegt einen
reellen Wert $u_j$ und dessen Zeitableitung $p_j$ (Inertialmasse eins).
Die lokale Differenz $r_j=u_{j+1}-u_j$ ist vorzeichenbehaftet, kein
Abstand zwischen sortierten Teilchen. Die Regel lautet

$$
\dot r_j=p_{j+1}-p_j,\qquad
\dot p_j=U'(r_j)-U'(r_{j-1}).
$$

Sie ist zeitumkehrbar durch $p\mapsto-p$ und erhaelt die
Ueberschussenergie $E=\sum_j[p_j^2/2+U(r_j)-U_*]$, wobei $U_*$ das
Minimum von $U$ ist. Fuer quadratsummierbare Stoerungen eines der unten
angegebenen Ruheprofile ist die Bilanz wohldefiniert: $U''$ ist auf
der reellen Achse beschraenkt, $U'$ verschwindet am Ruheprofil, und die
beiden Summanden in $\dot E$ heben sich nach Indexverschiebung auf.
Die gleiche Struktur kennt man aus der
[Literatur zu bistabilen Bindungen](https://www.mathematics.pitt.edu/sites/default/files/research-pdfs/0409.pdf),
insbesondere dort Gleichungen (2.1)--(2.2); das dort stueckweise
quadratische Potential wird nicht uebernommen.

## Was ein lokaler Empfaenger hier leisten kann

Die homogene Null-Differenz ist wegen $U''(0)=-11/18$ instabil.
Nutze stattdessen den spannungsfreien Hintergrund $r_j=r_*$ mit

$$
r_* = \frac32\sqrt{\log(18/7)},\qquad U_*=U(r_*)=U(-r_*).
$$

Die beiden Minima folgen aus
$U'(r)=r[-e^{-r^2/2}+(7/18)e^{-r^2/18}]$; fuer positives $r$ wechselt
die Klammer bei $r_*$ genau einmal von negativ nach positiv.
Jede Wahl $r_j\in\{-r_*,r_*\}$ bei $p_j=0$ ist ein exaktes
Gleichgewicht mit $E=0$. Einzelne umgeklappte Bindungen sind im
lokalen Differenzreadout punktfoermig. Beliebige getrennte
Praeparationen beeinflussen sich im Gleichgewicht nicht. Wird nur A
umgeklappt, kann $u$ rechts von A eine konstante Verschiebung haben;
der lokale B-Zustand in $r,p$ bleibt exakt derselbe. Es wird keine
gemeinsame Verschiebung von $u$ als Paareffekt gewertet.

Zwei Gegenproben entscheiden den schwachen Paartest:

1. **Mit oder ohne B dieselbe lineare Dynamik.** Weil $U$ gerade ist,
   haben beide Minima dieselbe Kruemmung $\kappa=U''(r_*)>0$.
   Die Variation $h_j$ von $r_j$ ueber jedem Vorzeichenmuster gehorcht
   $\ddot h_j=\kappa(h_{j+1}-2h_j+h_{j-1})$. Die gesamte lineare
   Antwort einer links gesetzten Stoerung im lokalen Differenzreadout
   ist daher gleich, ob die rechte Marke vorliegt oder nicht.
2. **Kein Ortswechsel unter der Energieschwelle.** Sobald eine
   Markierung den Ort wechselt, muss mindestens ein $r_j$ durch null.
   Schon dieses eine Glied kostet

$$
\Delta U = U(0)-U_* = \frac{28}{9}(7/18)^{1/8}-\frac52 > 0.
$$

   Alle anderen Energiebeitraege sind nichtnegativ. In einer
   geschlossenen Fortsetzung mit $E<\Delta U$ bleibt jedes
   Vorzeichen exakt am selben Gitterplatz, unabhaengig von Dauer
   der Beobachtung und Abstand der Marken. Die Energie wird nach
   der Vorbereitung oder einem einmaligen Impuls bilanziert.

Bei hinreichend kleinem $E$ bleiben alle Glieder nahe ihrem jeweiligen
Minimum. Die positive Kruemmung dort begrenzt dann auch die
Quadratsumme der Abweichungen vom vorbereiteten Profil. Die gleiche
Barriere schuetzt die Marke und verhindert ihre schwache Mobilitaet.
Oberhalb der Schwelle sind
nichtlineare Umschaltungen und Streuung **nicht** ausgeschlossen.
Aus ihnen wuerde ohne weiteren Nachweis keine identitaetserhaltende
Paarwechselwirkung folgen. Null Ueberschussenergie im Ruheprofil
ist hier ein Ergebnis der unabhaengigen, entarteten Bindungsminima,
kein Satz ueber Masse in anderen Modellen oder das native FIFO.

**Konsequenz:** Den statischen oder schwach angeregten Kandidaten
nicht weiter durch Varianten desselben Eintrags durchsuchen.
Eine Erweiterung muesste aus ihrer eigenen Regel zeigen, warum ein
lokaler Traeger eine von null getrennte Ruheenergie besitzt und sich
als erkennbarer Traeger bewegen bzw. auf einen zweiten reagieren kann.
