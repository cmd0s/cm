# Jeden krok wyszukiwania ECPP w MPI

[step.py](step.py) porównuje profile na tych samych wejściach. Indeks `i` oznacza
wiersz od zera w `proof.cert1`. Skrypt kopiuje pierwsze `i` pełnych wierszy do
osobnego katalogu każdej próby. CM dostaje oryginalną liczbę początkową, więc
zachowuje ograniczenia dyskryminantu i historię ścieżki. Dopisuje jeden krok
od tego samego `p`. Kolejna próba znów startuje z danych źródłowych, nawet
jeśli poprzedni profil wybrał inne `q`.

## Krótka próba

Z katalogu głównego repozytorium po [przygotowaniu środowiska](README.md)
zbuduj wersję `omc2` z obsługą pojedynczego kroku. Profil `inv26` wymaga też
[opcjonalnego potęgowania FLINT](arith/README.md).

```sh
CM_BUILD_PREINV=1 lab/build-mac.sh omc2
export CM_BENCH_BUILD=omc2
```

Wskaż katalog zakończonego pomiaru z [bench.py](bench.py). Jeśli brakuje
źródła z przykładu, można utworzyć je raz pod wolną etykietą.

```sh
python3 -B lab/bench.py omc2-first --cases p1001 --profiles fixed24 \
  --ranks 12 --verify-threads 11
```

Sam pomiar wykonuje po jednym lokalnym uruchomieniu MPI na parę indeksu i
profilu. Poniższe polecenie daje dziewięć próbek.

```sh
python3 -B lab/step.py probka-01 \
  --source .cm-lab/runs/omc2-first/p1001-fixed24-1 \
  --indices 0 4 9 --profiles fixed24 auto26 inv26 --ranks 12 --timeout 120
```

Użyj nowej etykiety dla każdego powtórzenia. Profile uruchamiają się po kolei,
w odwrotnej kolejności co drugi indeks. `--ranks` obejmuje koordynatora i
przyjmuje 2–16, domyślnie 4. `--timeout` ogranicza każdą próbę osobno do
1–3600 sekund, domyślnie 120. Przekroczenie limitu kończy serię.

## Jak czytać wynik

W `.cm-lab/steps/probka-01/` plik `complete.json` potwierdza ukończenie
wszystkich prób i zawiera SHA-256 metadanych oraz obu plików CSV.

- `samples.csv` podaje rzeczywiste `B`, wybrane `D` i dziesiętne `q` (w arkuszu
  importuj jako tekst). `gain_bits` to różnica długości bitowych `p` i `q`.
  `search_s` mierzy czas ścienny szukania dyskryminantu wraz z komunikacją MPI
  i logowaniem. `s_per_bit` to `search_s / gain_bits` dla dodatniego zysku.
- `setup_s` sumuje przygotowanie tablicy liczb klas (`classes_s`), iloczynu
  liczb pierwszych (`primorial_s`) i tablicy liczb pierwszych (`primes_s`).
  `wall_s` obejmuje całe wywołanie, łącznie ze startem i zamknięciem MPI.
  Pełny przebieg może wielokrotnie wykorzystywać te same tablice.
- `gcd_s`, `prp_s`, `qroots_s`, `cornacchia_s` i `disc_s` mierzą części
  wyszukiwania. Czasy i liczniki pochodzą z przyrostów statystyk CM dla
  bieżącego kroku. `prp_count` obejmuje też testy wykonane spekulacyjnie.
- `batches.csv` pokazuje numer rundy, numer partii w kroku, liczbę testów,
  zakres zysku kandydatów i czas partii. Przy dynamicznym dokładaniu pracy
  partia kończy się dopiero po odebraniu wszystkich odpowiedzi.
- Oba pliki zawierają SHA-256 programu, prefiksu, logu i dopisanego wiersza
  wraz z licznikami, czasami i dwoma końcowymi znakami LF. Do porównań
  matematycznych służą `D` i `q_sha256` w `samples.csv`. Skróty `p_sha256`
  i `q_sha256` dotyczą zapisu dziesiętnego bez końca linii.

Dla tego samego zestawu indeksów dziel sumę czasów wyszukiwania przez sumę
zysków w bitach. Uwzględnij też kroki z zerowym lub ujemnym zyskiem.

```sh
python3 -B - <<'PY'
import csv
from pathlib import Path
root = Path(".cm-lab/steps/probka-01")
if not (root / "complete.json").is_file():
    raise SystemExit("Nieukończona seria")
with (root / "samples.csv").open(newline="") as stream:
    rows = list(csv.DictReader(stream))
for profile in sorted({r["profile"] for r in rows}):
    group = [r for r in rows if r["profile"] == profile]
    bits = sum(int(r["gain_bits"]) for r in group)
    seconds = sum(float(r["search_s"]) for r in group)
    print(profile, bits, "bitów", f"{seconds/bits:.6f} s/bit" if bits > 0 else "brak zysku")
PY
```

## Granice weryfikacji

Skrypt otwiera źródło tylko do odczytu pod blokadą współdzieloną.
[report.audit](report.py) kontroluje zapis poprzedniej weryfikacji, certyfikat,
pola Primo i spójność łańcucha. Wymagane są sumy kontrolne obu plików
`proof.cert1` i `proof.cert2` w `result.json`. Skrypt sprawdza też relacje
arytmetyczne, ciągłość i brak cykli.

W każdej próbie CM działa z `CM_ECPP_MPI_ONE_STEP=1` i `-1 -g -v -f proof`.
Skrypt odrzuca m.in. zmianę prefiksu, niepełny zapis, błędną głębokość,
rozbieżną liczbę testów PRP i pliki fazy drugiej. **Nowy wiersz jest tylko
próbką wyszukiwania.** Skrypt nie uruchamia fazy drugiej ani weryfikacji CM
czy GP. Wpływ wyboru `q` na dalszy łańcuch i koszt całego dowodu trzeba
zmierzyć osobno przez `bench.py`.
