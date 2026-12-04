# Nhóm 7 · Mô phỏng BER cho chuyển tiếp DF trên kênh Rayleigh

Đồ án cuối kỳ tái hiện Figs. 2–7 của Bao và Kong (2009), [DOI 10.1109/JCN.2009.6388392](https://doi.org/10.1109/JCN.2009.6388392), bằng **MATLAB R2026b**. Mô phỏng dùng MATLAB cơ bản, không cần Communications Toolbox.

## Hồ sơ nộp

- [Báo cáo chi tiết PDF](report/main.pdf) và [nguồn LaTeX](report/main.tex). Phần lý thuyết dẫn từ xác suất xác định tập relay đến BER PAM, QAM và PSK, kèm các bước kiểm chứng và phân tích kết quả.
- [Bài tóm tắt IEEE PDF (Tiếng Việt)](report/ieee/paper.pdf) và [nguồn IEEEtran](report/ieee/paper.tex). Nguồn tách các mục trong cùng thư mục, đọc bảng ở `report/tables` và hình ở `results/figures`.
- [Bài báo IEEE PDF (English)](report/ieee_en/paper.pdf) và [nguồn IEEEtran tiếng Anh](report/ieee_en/paper.tex). Dùng chung hình vector ở `results/figures` và danh mục tài liệu `[1]–[12]` ở `report/references.tex`.
- Mã MATLAB trong `matlab/`, `run_all.m` và `tests/`. [Slide bảo vệ](report/slides/defense.pdf) và [câu hỏi phản biện](report/defense_notes.md) nằm trong thư mục báo cáo.

Từ `report/` chạy `xelatex main.tex` ba lần để ổn định mục lục và các danh mục. Từ `report/ieee/` chạy `xelatex paper.tex` hai lần. Bản IEEE dùng lớp IEEEtran journal hai cột, A4, 10 pt. Cả hai dùng Times New Roman và Cambria Math cho phần ký hiệu toán.

## Chạy lại

Từ thư mục gốc repo trong MATLAB:

```matlab
addpath('tests');
check_project
run_all('full')
addpath('matlab'); reproduction_diagnostics
```

- `run_all('quick')` dùng lưới thưa để xác nhận cài đặt. `run_all('standard')` giới hạn 2 triệu ký hiệu ở các điểm mô phỏng thích nghi. Bản kết quả nộp được sinh bằng `run_all('full')`, giới hạn 30 triệu ký hiệu tại những điểm này.
- `run_all('full',[2 5 7])` chạy một số hình. Dùng số 8 cho tìm relay tối ưu, 9 cho mô phỏng theo khung và 10 cho đối chiếu theo ký hiệu phát. Các lần chạy lại ghi đè kết quả của các kịch bản đã chọn.
- `run_all('plot')` dựng lại hình từ CSV. Các bảng trong báo cáo ghi dữ liệu của lần chạy đi kèm commit và cần cập nhật nếu đổi tham số.

## Đổi mô hình hoặc tham số

`experiment_scenarios.m` khai báo cấu hình Figs. 2–7. `lambda = [lambda_SD, lambda_SR(1:N), lambda_RD(1:N)]` chứa các độ lợi trung bình dương. Trục SNR là tổng năng lượng phát danh định trên mỗi bit. Mỗi nút dùng phần bằng tổng chia cho `N+1`.

`rayleigh_df_mc` mô phỏng tín hiệu đã bù pha, fading Rayleigh, mã Gray và relay chỉ phát khi giải mã đúng. `frame=L` đặt số ký hiệu mỗi khung với fading cố định trong khung.

`rayleigh_df_ber` dùng mặc định `"paper"` để tính theo SER trung bình như bài báo. Đối số thứ sáu `"symbol"` giữ cùng ký hiệu phát khi tính xác suất relay và khi đếm kỳ vọng số bit sai. Đối số thứ năm `"expansion"` là biểu thức đóng SC để kiểm tra tại SNR vừa. Dùng `"cdf"` cho cả dải SNR nhờ tích CDF ổn định. MRC tính bằng biến đổi Laplace dạng tích.

## Nguồn số liệu và cách đọc

- `results/data/` chứa BER, SNR, số lỗi, số bit, số khung, sai số chuẩn mô tả theo khung và seed. Các điểm `skipped_rare` dự kiến dưới 10 lỗi tại giới hạn lấy mẫu. Điểm `below_error_target` có 1–199 lỗi, điểm `zero_errors` có 0 lỗi, và `not_requested` chưa chạy Monte Carlo. `results/figures/` chứa PDF vector và PNG.
- Fig. 6 thay đổi cả giá trị trung bình và tính đồng nhất của gain. Fig. 7 dùng một vector gain U(0,1) cố định, chung cho SC và MRC, trong `fig7_lambda.csv`.
- `ext1.csv` quét 0–8 relay. `ext2.csv` khảo sát ba độ dài khung với phát hiện lỗi lý tưởng. Đường lý thuyết cho `L=1` dùng mô hình theo ký hiệu phát chung.
- `audit.csv` so hai mô hình BER với Monte Carlo cỡ mẫu cố định. Chế độ full dùng 5 triệu ký hiệu mỗi điểm của thí nghiệm này. Hình audit dùng thanh ±1,96 SE theo khung một ký hiệu. SE từ các điểm dừng thích nghi chỉ dùng để mô tả dao động.

- Phép đối chứng gain và ổn định số ghi hai CSV là gain_matched.csv và sc_tail.csv. Chạy reproduction_diagnostics sau khi thêm matlab/ vào MATLAB path.
