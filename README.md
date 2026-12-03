# Nhóm 7 · BER của hệ thống chuyển tiếp DF trên kênh Rayleigh

Dự án tái hiện Figs. 2–7 của Bao và Kong (2009), [DOI 10.1109/JCN.2009.6388392](https://doi.org/10.1109/JCN.2009.6388392), bằng **MATLAB R2026b**. Hai thí nghiệm mở rộng khảo sát số relay tối ưu theo BER và chuyển tiếp chọn lọc theo khung. Mã mô phỏng dùng MATLAB cơ bản.

## Chạy từ thư mục gốc

```matlab
addpath('tests');
check_project
run_all('standard')
```

- `run_all('quick')` kiểm tra nhanh ở lưới SNR thưa. `run_all('full')` cho tối đa 30 triệu ký hiệu trên mỗi điểm mô phỏng.
- `run_all('standard',[2 5 7])` chạy các hình được chọn. Dùng số 8 và 9 cho hai mở rộng.
- `run_all('plot')` vẽ lại từ CSV. Các chế độ tính toán ghi đè kết quả cho những hình được chọn.
- Từ thư mục `report`, chạy `xelatex main.tex` hai lần để dựng báo cáo tiếng Việt.

## Mô hình và dữ liệu

`rayleigh_df_mc` mô phỏng tín hiệu đã bù pha, Rayleigh phẳng độc lập giữa các liên kết, mã Gray và chuyển tiếp khi giải mã đúng. Trục hoành là tổng SNR phát trên mỗi bit. Công suất danh định trên mỗi nút bằng tổng công suất chia cho `N+1`.

`rayleigh_df_ber` tính kỳ vọng BER bằng tích phân xác định. SC dùng hàm phân bố tích để tránh triệt tiêu số học ở BER thấp. Tùy chọn `"expansion"` kiểm tra chéo bằng khai triển bao hàm–loại trừ tại SNR vừa. MRC dùng biến đổi Laplace dạng tích và hỗ trợ các nhánh đồng nhất.

- `results/data/` chứa BER lý thuyết, BER mô phỏng, số bit, số lỗi, số khung và seed. Chế độ standard dừng sau một lô khi đủ 200 lỗi bit hoặc đạt 2 triệu ký hiệu. Điểm dự kiến ít hơn 10 lỗi tại giới hạn được đánh dấu `skipped_rare`. Điểm kết thúc với 1–199 lỗi được đánh dấu `below_error_target`. Điểm có 0 lỗi được lưu với `zero_errors`.
- `results/figures/` chứa PDF vector và PNG. Ký hiệu mô phỏng chỉ xuất hiện tại các điểm có BER dương.
- Fig. 6 dùng hai bộ độ lợi của bài báo. Bộ i.i.d. có gain trung bình lớn hơn ở mọi liên kết, nên đường cong phản ánh cả chênh lệch mức gain.
- Fig. 7 dùng một hiện thực cố định của chín gain U(0,1) được ghi trong `fig7_lambda.csv` và chia sẻ giữa SC và MRC. Bài báo chỉ công bố phân bố.
- Mở rộng theo khung giữ gain cố định trong cả khung. Relay chỉ phát khi toàn bộ khung được giải mã đúng, giả lập phát hiện lỗi lý tưởng. Lỗi bit trong cùng khung có thể tương quan.


Bộ slide bảo vệ nằm trong `report/slides/`. Biên dịch `defense.tex` bằng XeLaTeX với gói Beamer. Câu hỏi và ghi chú bảo vệ nằm trong `report/defense_notes.md`.
