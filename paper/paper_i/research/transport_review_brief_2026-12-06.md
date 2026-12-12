# Paper I: Fachliche Sichtung des nichtlinearen Transports

Stand: 2026-12-07. Diskussionsgrundlage fuer Olaf Lechtenfeld.

Die [englische Lesefassung als PDF](transport_discussion.pdf) buendelt
Modell, die drei Saetze und ihre Beweise fuer eine fachliche Sichtung.
Sie ist eine separate Diskussionsfassung, keine neue Einreichungsfassung.

**Leitfrage:** Laesst sich innerhalb derselben beschraenkten Kraftregel
der Unterschied zwischen gewoehnlicher Langzeitdiffusion und einer
kritischen, nichtlinearen Zwischenskala kontrolliert herleiten?
Das Modell und die reduzierte Gleichungsform sind keine
Neuheitsansprueche. Zur Bewertung steht ihr konkreter Zusammenhang
fuer ein diskretes Gedaechtnis, das leer startet und beliebig viele
Altersstufen enthalten kann.

## Zwei Ergebnisse, zwei Grenzwerte

Ein Laeufer liest seine vergangenen Positionen mit Gewichten
$w_j=(1-q)q^j$, $0<q<1$, und unabhaengigem isotropem Gaussrauschen der
Amplitude $\varepsilon>0$ pro Update. Abgeschnittene Gewichte werden nicht
nachnormiert. Der Ort startet bei $x_0=0$; gespeichert wird zuerst $x_1$.

**Feste Kraft und festes Rauschen.** Bei beschraenkter radialer
Gausskraft konvergiert $x_{\lfloor Nt\rfloor}/\sqrt{N}$ vom leeren
Start zu einer Brownschen Bewegung mit strikt positiver Kovarianz.
Der Horizont $H_N\to\infty$ ist innerhalb eines Laufs fest und darf
zwischen Laeufen beliebig langsam wachsen. Der
[Langzeitbeweis](transport_scope_2026-12-01.md) koppelt kuenftige
*Inkremente*, nicht den vollen unendlichen Speicher.

**Kritische Steigung und wachsende Kraftreichweite.** Fuer einen rein
abstossenden Gausskernel bleibt die lineare Steigung bei $(1-q)/q$.
Waechst die Breite so, dass $R_N/N\to r\in(0,\infty)$, konvergiert
$x_{\lfloor Nt\rfloor}/N^{3/2}$ zur integrierten Geschwindigkeit
$\int_0^t V_s\,ds$. Der [Zeitskalenbeweis](critical_saturation_crossover_2026-12-06.md)
liefert

$$
dV=-\beta|V|^2V\,dt+(1-q)\varepsilon\,dW,\qquad
\beta=\frac{1+4q+q^2}{2(1-q)r^2}.
$$

Fuer $r=\infty$ verschwindet die kubische Daempfung; es bleibt
integrierte Brownsche Bewegung.

Die Koeffizienten oben gelten fuer den ungekuerzten Speicher.
Der [erweiterte Grenzwert](critical_memory_cutoff_2026-12-07.md)
gilt auch bei festem endlichem $H\ge2$ oder beliebig langsam wachsendem
Horizont, wenn die kritische Steigung fuer das tatsaechliche Fenster
auf $1/\sum_{j<H}j w_j$ gesetzt wird. Eine Abweichung der
linearen Rueckkopplung von Ordnung $N^{-1}$ bleibt als linearer
Driftterm sichtbar. Die fruehere Bedingung $N\sum_{j\ge H_N}j w_j\to0$
unterdrueckt diesen Term, wenn man die kritische Steigung des
ungekuerzten Speichers beibehaelt. Schon mit $H=2$ gibt es das
$N^{3/2}$-Regime; es zeigt fuer sich kein langes Gedaechtnis.
Weil $x_n/R_N$ exakt der Prozess mit Einheitsbreite und Rauschamplitude
$\varepsilon/R_N$ ist, entspricht die zweite Skalierung einem
kritischen Schwachrauschgrenzwert.
Die [endliche Fehlerschranke](critical_saturation_crossover_2026-12-06.md#a-finite-critical-window-at-fixed-width)
kontrolliert die fruehe RMS-Abweichung vom kritischen linearen
Pfad. Auf der kritischen Skala tragen die drei Fehler die Faktoren
$(\varepsilon N/R)^2$, $N\sum_{j\ge H}j w_j$ und $N^{-1/2}$ fuer
Kraftsaettigung, Trunkierung und leeren Start.

**Verbindung fuer zwei Speicherplaetze.** Fuer $H=2$ kann der
[Langzeitkoeffizient aus der kritischen Grenzgleichung](critical_diffusion_bridge_2026-12-07.md)
tatsaechlich auf die diskrete Regel zurueckuebertragen werden.
Im Grenzwert kleinen Rauschens geht die Positionskovarianz pro
Schritt, geteilt durch $R^2$, gegen die integrierte Korrelation
der kubisch gedaempften Geschwindigkeit. In einer Dimension
ergibt das rund $1{,}95$ in der Kovarianzkonvention hier.
[Lindner, Gl. (13)](https://doi.org/10.1007/s10955-007-9438-2)
berechnet den kontinuierlichen Koeffizienten bereits; der
Beitrag ist die kontrollierte Uebertragung samt Annaeherung
des mittleren Verschiebungsquadrats vom leeren Start. Keine
quantitative spaete Schranke fuer laengere Speicher.
Nachtrag 2026-12-12: Die [stationaere Geschwindigkeitsgrenze](critical_stationary_velocity_2026-12-12.md)
gilt inzwischen auch bei laengerem und beliebig wachsendem Horizont.
Die [gleichmaessige Korrelationsschranke](critical_covariance_tail_2026-12-12.md)
schliesst auch den Rest fuer grosse reskalierte Zeiten ein. Damit gilt
der Transfer des Langzeitkoeffizienten fuer feste und beliebig
wachsende Horizonte beim jeweils exakt kritischen Gain. Der
[Anschluss vom leeren Start](critical_empty_start_crossover_2026-12-12.md)
begrenzt auch die Abweichung der normierten endlichen Varianz vom
Langzeitkoeffizienten durch $C/(n\varepsilon/R)$, gleichmaessig in $H$.
Die bisherige PDF-Fassung von 2026-12-07 und das Manuskript bleiben
unveraendert.

**Erster nativer Abgleich.** [I-TRANSPORT-01](../../../reports/project/meta/preregistration/paper_i_critical_native_gate_2026-12-12.md#ergebnis-des-freigegebenen-aufrufs)
besteht fuer $d=1,H=2,\varepsilon/R=1/64$ an den festen Zeiten
$n\varepsilon/R=1,4$ in zwei Replikatgruppen. Freie Kontrolle und
kubisches Vorhersageband bestehen; die ungesaettigte lineare
Gegenrechnung liegt ausserhalb der Intervalle. Das ist eine
numerische Pruefung eines festen Regimes, nicht des Langzeitexponenten
oder des Grenzwerts fuer beliebige Horizonte.

## Abgrenzung zu unmittelbaren Vorarbeiten

- [Fagan, McBride und Koralov, Gl. (2.3)](https://doi.org/10.1098/rsif.2022.0700):
  Unser radiales altersgewichtetes Kraftmodell und seine Euler-Diskretisierung
  sind Spezialfaelle ihrer Formulierung, wenn externe Driftterme entfallen.
- [Milisic, Meunier und Roux, Abschnitte 5 und 6](https://doi.org/10.2139/ssrn.6659876):
  Die lineare exponentielle Referenz und ihr kritischer integrierter
  Brownscher Beitrag haben ein direktes Gegenstueck in der Literatur.
  Deren linearer Kraftterm ist unbeschraenkt; die genaue diskrete
  [Parameterzuordnung](aging_full_text_comparison_2026-10-25.md) ist bekannt.
- [Kopp und Klapp, Abschnitte II bis IV](https://arxiv.org/html/2210.03182v3):
  Eine kontinuierliche Dynamik mit *einem* Verzoegerungsalter zeigt
  Gaussfeedback nahe einer Bewegungsschwelle, mit deterministischer
  Analyse und stochastischen Vergleichen. Das grenzt die physikalische
  Interpretation ein; ihr Modell ist keine geometrisch gewichtete Summe.
- [Lingala und Sri Namachchivaya, Abschnitt 8](https://arxiv.org/abs/1403.3029v4):
  Die Reduktion kritischer, rauschgetriebener Verzoegerungssysteme auf
  eine SDE ist bekannt, auch fuer eine einfache Nullwurzel. Hier sind
  die diskrete geometrische Summe, der explizite Koeffizient und die
  Kontrolle von leerem Start und abgeschnittenem Speicher zu bewerten,
  nicht die Idee einer stochastischen Normalform.

## Fragen fuer die Sichtung

1. **Tragen die Beweise?** Im Langzeitgrenzwert ist besonders die
   gleichmaessige Kontrolle der Martingalvarianz ueber die Horizonte
   zu pruefen. Im kritischen Grenzwert ist es der Ersatz der Lagvektoren
   durch die langsame Geschwindigkeit, zunaechst gestoppt und dann
   mit entfernter Stoppschranke. Fuer die endlichen Horizonte kommt
   die gleichmaessige Invertierbarkeit des Lagfilters hinzu.
2. **Ist das ein eigener Beitrag?** Liefert die Kombination aus
   gleichmaessiger Diffusionsaussage und expliziter kritischer Reduktion
   ueber die bekannte Normalform hinaus genug, oder ist sie eine
   nuetzliche, aber routinemaessige Spezialisierung?
3. **Welche Luecke entscheidet?** Reicht die quantitative Verbindung
   fuer den kuerzesten nichttrivialen Speicher zusammen mit den allgemeineren
   Pfadgrenzwerten, oder muss auch die spaetere Annaeherung an die
   Diffusion bei laengerem Speicher abgeschaetzt werden? Die
   bisherigen Radiusdaten koennen diese Frage nicht beantworten.

Die eingefrorene Manuskriptfassung bleibt die lineare Baseline. FIFO-
Orbits, Wechselwirkung und das Fernziel gehoeren nicht zu diesem Beitrag.
