# Gate I-TRANSPORT-01: Kritischer Uebergang im kleinsten nativen Speicher

Stand: 2026-12-12. Praeregistriert; der freigegebene Aufruf am
vorgeprueften Ausgabeort hat **bestanden**. Der fruehere technische
Abbruch vor dem ersten Modellschritt bleibt unten dokumentiert.
Ein Claim aus dem [Claim-Register](../../../../docs/status/paper_claims.md#claim-register):
Der [analytische kritische Uebergang vom leeren Start](../../../../paper/paper_i/research/critical_empty_start_crossover_2026-12-12.md)
soll in einem festen Regime am nativen Update sichtbar sein. Ein Pass
bestaetigt dieses Regime numerisch, nicht den Satz fuer alle Horizonte.

## Festes Modell und einzige Variation

Unveraendertes `src` aus `9ce9dbf6f387a34b7251ebe984fcaa89bf33b3ef`,
native NumPy-API `simulate_finite_memory` mit leerer History, $d=1$,
$H=2$, $q=1/2$, Delta-Deposition und Speichermasse eins. Nur der
repulsive Gausskernel mit Amplitude und Breite $R$ gleich eins ist
aktiv; $\varepsilon=1/64$. Vergleiche zuerst $\eta=0$ und dann
$\eta=4$; das ist exakt kritisch, weil der einzige wirksame Alterswert
$w_1=1/4$ ist. Keine Aenderung von Rauschgesetz, Kernel oder Auslese.
Aufzeichnungen bei $n=64,256$ entsprechen $n\varepsilon/R=1,4$.
Zwei vorher festgelegte Replikatgruppen mit je 2048 Seeds: `10000..12047`
und `90000..92047`. Innerhalb beider Gruppen sind die Seeds zwischen
den Armen gepaart; unabhaengige Replikate sind ganze Laeufe, keine
Zeitpunkte. Beide Gruppen werden unveraendert ausgewertet.

## Vorhersage, Gegenprobe und Urteil

Die Messgroesse ist der Replikatmittelwert von $x_n^2/(nR^2)$
(Erwartungswert von $x_n$ ist null). Im freien Arm ist der exakte Wert
$(\varepsilon/R)^2$ an beiden Zeiten. Im kritischen Arm dient
$t^{-1}\mathbb E[(\int_0^t U_s\,ds)^2]$ mit $dU=-U^3dt/2+dW$, $U_0=0$,
als unabhaengige Referenz: rund `0.23770017` und `1.07182730`. Die
Werte stammen aus der deterministischen Rueckwaertsgleichung fuer die
ersten beiden Integralmomente, nicht aus nativen Bahnen: Bei Generator
$L$ ist $\partial_t m_1=Lm_1+u$, $\partial_t m_2=Lm_2+2um_1$, beide
mit Nullstart. Der Runner nutzt reflektierende Grenzen, Raten mit
Detailgleichgewicht fuer $V(u)=u^4/4$ und Crank--Nicolson. Vier feste
Gitter (Halbbreite, inverser Orts- und Zeitschritt): `(4,16,512)`,
`(4,32,1024)`, `(5,32,1024)`, `(5,64,2048)`. Die Referenz muss auf
beiden Messzeiten ueber alle Gitter innerhalb `0.15%` bleiben. Das
ist ein numerischer Aufloesungscheck, kein Intervallbeweis.

Die ungesaettigte kritische Regel hat als exakte Gegenrechnung
$[1+(n-1)n(2n-1)/6](\varepsilon/R)^2/n$; ihre Werte liegen oberhalb
beider definierten kritischen Baender. Das Gate prueft also mehr als
eine beliebige Abweichung vom freien Arm.

1. **Nullkontrolle:** Exakte Chi-Quadrat-Intervalle fuer das Verhaeltnis
   zum freien Sollwert muessen bei beiden Zeiten und Gruppen ganz in
   `1 +/- 15%` liegen. Andernfalls Stopp vor dem kritischen Arm,
   `technical-inconclusive`. Das entscheidet den Transportclaim nicht.
2. **Kritischer Arm:** Je Gruppe und Zeit Student-t-Intervalle fuer die
   unabhaengigen quadrierten Endpunkte (approximativ). Alle vier
   Intervalle ganz im jeweiligen Referenzband `+/- 20%` ergeben `pass`.
   Liegen an derselben Zeit beide Intervalle vollstaendig und in
   derselben Richtung ausserhalb des Bands, ist das ein `fail` fuer
   dieses numerische Regime, kein Gegenbeweis zum Grenzwertsatz.
   Sonst `inconclusive`. Pro Intervall Schwanzwahrscheinlichkeit
   `0.05/(2*8)`; die Bonferroni-Aussage ist im kritischen Arm nominal.
3. **Abbruch:** Ein Aufruf, ein CPU-Thread, maximal fuenf Minuten
   insgesamt und hoechstens 2,097,152 native Updates. Kein Nachlaufen,
   kein Retuning, kein weiterer Horizont. Unvollstaendige Ausgabe ist
   ein technischer Abbruch. Rohpositionen und `summary.json` aufheben;
   auch ein negativer Befund bekommt genau einen Lernpunkt im Register.

Der [Runner](../../../../paper/paper_i/scripts/critical_native_gate.py)
hat einen getrennten Modus `--reference-only`, der keine Bahnen startet.
Der native Modus `--native-approved-output` bleibt bis zur einmaligen
Freigabe gesperrt. Er startet genau einen Prozess mit fester Frist;
`summary.json` erscheint erst nach vollstaendiger Auswertung. Der
Abbruch nach einer gescheiterten Nullkontrolle ist mit Stellvertreterdaten
geprueft, nicht am Grundmodell. Kein Folgegate wird hiermit freigegeben.

## Abschluss des einmaligen Aufrufs

Der freigegebene Aufruf endete beim Anlegen des Ergebnisordners
(`PermissionError`, Windows-Zugriffsfehler 5). Dieser Schritt liegt
vor `native_positions(0.0)`. Der Ergebnisordner wurde nicht angelegt;
kein nativer Schritt, kein Kontrollarm und kein kritischer Arm liefen.
Urteil: `technical-inconclusive`, keine Aussage ueber den Transportclaim.

**Lernpunkt:** Den Ausgabeort mit Anlegen, Schreiben und atomarem
Umbenennen vor der Lauf-Freigabe pruefen. Genau diese Operationen
wurden danach in einem temporaeren Ordner unter dem freigegebenen
Projektwurzelpfad geprueft, ohne Aufruf des Grundmodells. Der Aufruf
unten erhielt eine eigene Freigabe. Regel, Seeds, Kriterien und Budget
blieben unveraendert. Dieser technische Abbruch zaehlt nicht.

## Ergebnis des freigegebenen Aufrufs

**Urteil: `pass` fuer genau $d=1,H=2,\varepsilon/R=1/64$.**
Beide Replikatgruppen mit je 2048 Seeds bestanden die freie Nullkontrolle.
Die vier Intervalle der freien Varianz relativ zum exakten Soll liegen
insgesamt zwischen `0.8667` und `1.1075`, innerhalb `0.85..1.15`.
Der kritische Arm wurde daher wie vorgesehen ausgefuehrt.

| $n\varepsilon/R$ | Kubische Referenz | Gruppe 1: Mittel [Intervall] | Gruppe 2: Mittel [Intervall] | Lineare Gegenprobe |
| --- | ---: | ---: | ---: | ---: |
| 1 | 0.23770 | 0.24156 [0.22403, 0.25910] | 0.22847 [0.21250, 0.24443] | 0.32557 |
| 4 | 1.07183 | 1.06237 [0.99092, 1.13382] | 1.03819 [0.97087, 1.10552] | 5.30212 |

Alle vier kritischen Intervalle liegen im vorregistrierten Band von
20 Prozent um die Referenz; die groesste relative Mittelwertabweichung
betraegt 3.88 Prozent. Die ungesaettigte lineare Gegenrechnung liegt
an beiden Zeiten ausserhalb beider Intervalle. Die acht Intervalle
wurden aus den archivierten Endpunkten ohne erneuten Lauf nachgerechnet.
[Maschinelles Ergebnis](../../../../paper/paper_i/evidence/critical_native_gate_2026-12-12/summary.json),
[freie Endpunkte](../../../../paper/paper_i/evidence/critical_native_gate_2026-12-12/free_positions.npy),
[kritische Endpunkte](../../../../paper/paper_i/evidence/critical_native_gate_2026-12-12/critical_positions.npy).

**Lernpunkt:** Im kleinsten nichttrivialen nativen Speicher trennt die
vorab festgelegte Varianzprobe kubische Saettigung von freier Diffusion
und ungesaettigter kritischer Spreizung; der naechste Vergleich kann
allein die Dimension aendern. Das belegt weder einen beobachteten
asymptotischen Diffusionsexponenten noch Formation oder Wechselwirkung.
