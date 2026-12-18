# COX1 Lab

İnsan, şempanze ve goril için 87 benzersiz COX1 dizisini karşılaştıran yerel web uygulaması. Üçlü karşılaştırmayla açılır. İkili modda aynı türden iki örnek de seçilebilir.

## İlk çalıştırma

Git ile indirmek için terminalde şu komutları çalıştırın.

```sh
git clone https://github.com/CaghanTU/bio.git
cd bio
```

Git kullanmıyorsanız [ZIP dosyasını indirin](https://github.com/CaghanTU/bio/archive/refs/heads/main.zip) ve içeriğini bir klasöre çıkarın.

| Sistem | Klasörde çift tıklayın | Terminalden başlatma |
| --- | --- | --- |
| Windows 10/11 x64 | `COX1.bat` | `.\COX1.bat` |
| macOS (Apple Silicon veya Intel) | `COX1.command` | `bash COX1.command` |

İlk açılışta internet gerekir. Başlatıcı, uv ile Python 3.12 ortamını hazırlar ve bağımlılıkları kurar. Mevcut bir `blastn` bulunamazsa [NCBI BLAST+ 2.17.0](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0/) arşivini indirir ve SHA-256 değerini doğrular. BLAST+ indirmesi sisteme göre yaklaşık 140–210 MB tutar. Kurulum birkaç dakika sürebilir. Yerel kurulum dosyaları `.runtime` klasöründe tutulur.

Uygulama tarayıcıda açılır. Açılmazsa terminalde yazan adresi kullanın. Varsayılan adres http://127.0.0.1:4610/ şeklindedir. Terminali açık tutun. Durdurmak için Ctrl+C tuşlarına basın.

## Güncelleme

Git ile indirdiyseniz uygulamayı durdurun, proje klasöründe `git pull --ff-only` çalıştırın ve aynı başlatıcıyı tekrar açın.

## Demo

- **Live Analysis** sekmesinde örnekleri ve puanları seçin. Auto-run kapalıysa karşılaştırma düğmesine basın.
- **Literature vs. our results** kartındaki sayfa ve satır bağlantıları seçilen örnekleri makalenin ekinde gösterir.
- **Sequence Alignments** sekmesinde baz farklarını ve boşlukları inceleyin.
- **Experiments** sekmesinde boşluk cezası, BLASTN word size, E-value ve dizi uzunluğunu değiştirin.
- **Export** ile sonuçları kaydedin. Hesaplamalar yerel olarak yapılır.

[Jackson ve Nijman (2020)](https://pubmed.ncbi.nlm.nih.gov/33196455/) tarafından listelenen mitokondri genomlarından 11 insan, 73 şempanze ve 3 gorile ait benzersiz COX1 dizisi seçildi. [Veri kaynağı ve kontroller](data/study/README.md).

## Kurulumu kontrol etme

Windows'ta `.\COX1.bat --check`, macOS'ta `bash COX1.command --check` komutu tarayıcı açmadan üç varsayılan çifti BLASTN ile karşılaştırır ve testleri çalıştırır. Sisteminizdeki bir BLASTN sürümünü kullanmak için `BLASTN_PATH` değişkenine çalıştırılabilir dosyanın tam yolunu verebilirsiniz.
