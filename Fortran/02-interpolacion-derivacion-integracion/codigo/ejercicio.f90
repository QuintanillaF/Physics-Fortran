program ejercicio
        use modulo_leer
        use modulo_mat
        implicit none

        real(8),allocatable::datos(:,:),x_vals(:),y_vals(:)
        real(8)::x_int,y_lagrange,y_newton,y_spline,y_real
        real(8),allocatable::DD(:,:)
        integer::nfilas,ncols,i,n
        real(8)::xmin,xmax,h
        real(8)::err_lag,err_new,err_spl
        integer::count_lag,count_new,count_spl
        real(8),allocatable::f_vals(:),deriv(:)
        real(8) :: i_rect, i_trap
        real(8)::error_r
        real(8), allocatable :: integral_real(:)
        real(8),allocatable:: x_deriv(:)
        integer:: x_min, x_max
       
        !Para la derivada
        real(8),allocatable::deriv_lag(:),deriv_new(:),deriv_spl(:)
        real(8),allocatable::f_vals_lag(:),f_vals_new(:),f_vals_spl(:)
        !Para reconstruir
        real(8),allocatable::f_rec_rect(:),f_rec_trap(:)
        real(8), allocatable :: f_rec_lagrange(:), f_rec_newton(:), f_rec_spline(:)
        real(8), allocatable :: f_rec_lagrange_trap(:), f_rec_newton_trap(:), f_rec_spline_trap(:)
        real(8)::err_rec_rect,err_rec_trap
        real(8) :: err_lagrange_rect, err_newton_rect, err_spline_rect
        real(8) :: err_lagrange_trap, err_newton_trap, err_spline_trap

        !paso
        print*,"Introducir el valor del paso (h):"
        read(*,*)h

        !Leo
        call leer_datos_sin_encabezado("funcion.a.dat",datos,nfilas,ncols)

        !Separo en vectores
        allocate(x_vals(nfilas),y_vals(nfilas))
        x_vals=datos(:,1)
        y_vals=datos(:,2)

        !determino numero de puntos
        call min_max(x_vals,xmax,xmin)
        n=int((xmax-xmin)/h)+1
        print*,"N",n

        x_min=int((0.2)*n)
        x_max=int((0.8)*n)
        !Inicializo matriz para Newton
        allocate(DD(nfilas,nfilas))

        count_lag=0.0d0
        count_new=0.0d0
        count_spl=0.0d0

        
        !print *, "x      | Lagrange    | Newton      | Spline"
        !print *, "---------------------------------------------"

        !Uso archivos para despues graficar 
        open(11,file="lagrange.dat",status="replace")
        open(12,file="newton.dat",status="replace")
        open(13,file="spline.dat",status="replace")
        open(14,file="funcion_real.dat",status="replace")

        do i=x_min,x_max
                x_int=xmin+i*h

                !Valor real
                y_real= 10.d0 * exp(-0.05d0 * x_int**2) * (sin(0.9d0 * x_int))**2 + 0.05d0 * x_int**2
                if(abs(y_real)>1e-12)then !Evito dividir por 0
                        !Lagrange
                        call lagrangePol(x_int,nfilas,x_vals,y_vals,y_lagrange)
                        err_lag=abs((y_real-y_lagrange)/y_real)
                        if(err_lag>0.1d0)then
                                count_lag=count_lag+1
                                print *, "Lagrange: x = ",x_int, "tiene un error de :",err_lag*100,"%"
                        end if

                        !Newton
                        call newtonPol(nfilas,x_int,y_newton,x_vals,y_vals,DD)
                        err_new=abs((y_real - y_newton) / y_real)
                        if(err_new>0.1d0)then
                                count_new=count_new+1
                                print *, "Newton: x = ",x_int, "tiene un error de :", err_new*100,"%"
                        end if

                        !Spline
                        call cubicspline(nfilas,x_vals,y_vals,x_int,y_spline)
                        err_spl=abs((y_real-y_spline)/y_real)
                        if(err_spl>0.1d0)then
                                count_spl=count_spl+1
                                print *, "Spline: x = ",x_int, "tiene un error de :", err_spl*100,"%"
                        end if
                end if


                write(11,*)x_int,y_lagrange
                write(12,*)x_int,y_newton
                write(13,*)x_int,y_spline
                write(14,*)x_int,y_real
                
         end do

         !mostrar resumen
         print*,"----------------------------------------------------"
         print*,"Cantidad de errores >10% por método:"
         print*,"Lagrange:",count_lag,"veces tiene un error >10%"
         print*,"Newton:",count_new,"veces tiene un error >10%"
         print*,"Spline cubico:",count_spl,"veces tiene un error >10%"

         !Conclusión
         if (count_lag < count_new .and. count_lag < count_spl) then
                 print *, "=> Lagrange tiene menor error relativo general."
         else if (count_new < count_spl) then
                 print *, "=> Newton tiene menor error relativo general."
         else
                 print *, "=> Spline cúbico tiene menor error relativo general."
         end if


         !Inciso 3:Derivo usando los interpoladores
         allocate(f_vals(n),deriv(n),x_deriv(n))
         allocate(deriv_lag(n),deriv_new(n), deriv_spl(n))
         allocate(f_vals_lag(n), f_vals_new(n), f_vals_spl(n))

         !Evaluo f(x) en los puntos
         do i=1,n
                x_deriv(i)=xmin+(i-1)*h
                call lagrangePol(x_deriv(i), nfilas, x_vals, y_vals, f_vals_lag(i))
                call newtonPol(nfilas, x_deriv(i), f_vals_new(i), x_vals, y_vals, DD)
                call cubicspline(nfilas, x_vals, y_vals, x_deriv(i), f_vals_spl(i))
                f_vals(i)= 10.d0 * exp(-0.05d0 * x_deriv(i)**2) * (sin(0.9d0 * x_deriv(i)))**2 + 0.05d0 * x_deriv(i)**2
         end do

         !Llamo a la subrutina
         call derivada_central(n, x_deriv, f_vals_lag, deriv_lag)
         call derivada_central(n, x_deriv, f_vals_new, deriv_new)
         call derivada_central(n, x_deriv, f_vals_spl, deriv_spl)
         call derivada_central(n,x_deriv,f_vals,deriv)

         !Muestro
         open(15,file="derivada.dat",status="replace")
         open(16, file="derivada_lagrange.dat", status="replace")
         open(17, file="derivada_newton.dat", status="replace")
         open(18, file="derivada_spline.dat", status="replace")
         do i=x_min,x_max
                write(15,'(F6.2,3X,F12.6)') x_deriv(i), deriv(i)
                write(16, '(F6.2,3X,F12.6)') x_deriv(i), deriv_lag(i)
                write(17, '(F6.2,3X,F12.6)') x_deriv(i), deriv_new(i)
                write(18, '(F6.2,3X,F12.6)') x_deriv(i), deriv_spl(i)
         end do
         close(15)
         close(16)
         close(17)
         close(18)


         !Inciso 4
         
         !Reconstrucción de la función desde la derivada
         allocate(f_rec_rect(n),f_rec_trap(n))
         allocate(f_rec_lagrange(n), f_rec_newton(n), f_rec_spline(n))
         allocate(f_rec_lagrange_trap(n),f_rec_newton_trap(n),f_rec_spline_trap(n))
         f_rec_lagrange_trap(x_min)=f_vals_lag(x_min)
         f_rec_newton_trap(x_min)=f_vals_new(x_min)
         f_rec_spline_trap(x_min)=f_vals_spl(x_min)
         f_rec_lagrange(x_min) = f_vals_lag(x_min)
         f_rec_newton(x_min) = f_vals_new(x_min)
         f_rec_spline(x_min) = f_vals_spl(x_min)
         f_rec_rect(x_min)=f_vals(x_min)
         f_rec_trap(x_min)=f_vals(x_min)

         do i=x_min,x_max
                !Rectangulo
                f_rec_rect(i+1)=f_rec_rect(i) +h*deriv(i)
                f_rec_lagrange(i+1)=f_rec_lagrange(i) +h*deriv_lag(i)
                f_rec_newton(i+1)   = f_rec_newton(i) +h*deriv_new(i)
                f_rec_spline(i+1)   = f_rec_spline(i) +h*deriv_spl(i)

                !Trapezoidal
                f_rec_trap(i+1) = f_rec_trap(i) +h*(deriv(i) + deriv(i+1))/2.d0
                f_rec_lagrange_trap(i+1) = f_rec_lagrange_trap(i) + h*(deriv_lag(i+1) + deriv_lag(i)) / 2.d0
                f_rec_newton_trap(i+1) = f_rec_newton_trap(i) + h *(deriv_new(i+1) + deriv_new(i)) / 2.d0
                f_rec_spline_trap(i+1) = f_rec_spline_trap(i) + h *(deriv_spl(i+1) + deriv_spl(i)) / 2.d0
         end do
         open(19,file="funcion_recon_rect.dat",status="replace")
         open(20,file="funcion_rec_lagrange.dat",status="replace")
         open(21,file="funcion_rec_newton.dat",status="replace")
         open(22,file="funcion_rec_spline.dat",status="replace")
         open(23,file="funcion_recon_trap.dat",status="replace")
         open(24,file="funcion_trap_lagrange.dat",status="replace")
         open(25,file="funcion_trap_newton.dat",status="replace")
         open(26,file="funcion_trap_spline.dat",status="replace")
         do i=x_min,x_max
                x_int=xmin+i*h
                write(19,'(F8.4,2X,F10.6,2X)')x_int, f_rec_rect(i)
                write(20,'(F8.4,2X,F12.6)') x_deriv(i), f_rec_lagrange(i)
                write(21,'(F8.4,2X,F12.6)') x_deriv(i), f_rec_newton(i)
                write(22,'(F8.4,2X,F12.6)') x_deriv(i), f_rec_spline(i)
                write(23,'(F8.4,2X,F10.6,2X)')x_int, f_rec_trap(i)
                write(24,'(F8.4,2X,F12.6)') x_deriv(i), f_rec_lagrange_trap(i)
                write(25,'(F8.4,2X,F12.6)') x_deriv(i), f_rec_newton_trap(i)
                write(26,'(F8.4,2X,F12.6)') x_deriv(i), f_rec_spline_trap(i)
              
         end do
         close(19)
         close(20)
         close(21)
         close(22)
         close(23)
         close(24)
         close(25)
         close(26)

         !Calculo los errores
         err_rec_rect = 0.0d0
         err_rec_trap = 0.0d0
         err_lagrange_rect = 0.0d0
         err_newton_rect = 0.0d0
         err_spline_rect = 0.0d0
         err_lagrange_trap = 0.0d0
         err_newton_trap = 0.0d0
         err_spline_trap = 0.0d0

         do i=x_min,x_max
                y_real = 10.d0 * exp(-0.05d0 * x_deriv(i)**2) * (sin(0.9d0 * x_deriv(i)))**2 + 0.05d0 * x_deriv(i)**2
                if(abs(y_real)>1e-12)then

                err_rec_rect = err_rec_rect + abs((-f_rec_rect(i) + y_real) / y_real)
                err_rec_trap = err_rec_trap + abs((-f_rec_trap(i) + y_real) / y_real)

                err_lagrange_rect = err_lagrange_rect + abs(+f_rec_lagrange(i)- y_real) /abs( y_real)
                err_newton_rect   = err_newton_rect   + abs(+f_rec_newton(i) - y_real) /abs( y_real)
                err_spline_rect   = err_spline_rect   + abs(f_rec_spline(i)- y_real) /abs( y_real)

                err_lagrange_trap = err_lagrange_trap + abs(f_rec_lagrange_trap(i) - y_real) /abs( y_real)
                err_newton_trap   = err_newton_trap   + abs(f_rec_newton_trap(i)- y_real) /abs( y_real)
                err_spline_trap   = err_spline_trap   + abs(f_rec_spline_trap(i) - y_real) /abs( y_real)
        else
                err_rec_rect = err_rec_rect + abs(f_rec_rect(i) - y_real)
                err_rec_trap = err_rec_trap + abs(f_rec_trap(i) - y_real)
                err_lagrange_rect = err_lagrange_rect + abs(f_rec_lagrange(i) - y_real)
                err_newton_rect   = err_newton_rect   + abs(f_rec_newton(i) - y_real)
                err_spline_rect   = err_spline_rect   + abs(f_rec_spline(i) - y_real)
                err_lagrange_trap = err_lagrange_trap + abs(f_rec_lagrange_trap(i) - y_real)
                err_newton_trap   = err_newton_trap   + abs(f_rec_newton_trap(i) - y_real)
                err_spline_trap   = err_spline_trap   + abs(f_rec_spline_trap(i) - y_real)
        end if
         end do

         !Promedios
         err_spline_rect = err_spline_rect / n * 100.d0
         err_spline_trap = err_spline_trap / n * 100.d0
         err_lagrange_trap = err_lagrange_trap / n * 100.d0
         err_lagrange_rect = err_lagrange_rect / n * 100.d0
         err_newton_rect = err_newton_rect / n * 100.d0
         err_newton_trap = err_newton_trap / n * 100.d0
         err_rec_rect=err_rec_rect / n * 100.d0
         err_rec_trap = err_rec_trap / n * 100.d0
         print*
         print*, "Reconstruir de f(x) desde la derivada :"
         print*, "Rectángulo compuesto: ", err_rec_rect, "%"
         print*, "Trapezoidal compuesto:", err_rec_trap, "%"
         print*, "  Lagrange:"
         print*, "    Rectángulo compuesto: ", err_lagrange_rect
         print*, "    Trapecio compuesto  : ", err_lagrange_trap
         print*, "  Newton:"
         print*, "    Rectángulo compuesto: ", err_newton_rect
         print*, "    Trapecio compuesto  : ", err_newton_trap
         print*, "  Spline:"
         print*, "    Rectángulo compuesto: ", err_spline_rect
         print*, "    Trapecio compuesto  : ", err_spline_trap
end program ejercicio
